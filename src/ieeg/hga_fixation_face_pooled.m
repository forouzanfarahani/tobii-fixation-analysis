%% High-gamma activity (HGA) locked to FIXATION onset: face vs non-face
%  POOLED across movies within a block.
%
%  Same contrast as hga_fixation_face.m, but pooled over several movies to raise
%  trial count. Pooling is EPOCH-LEVEL and safe:
%    - each movie is loaded and referenced SEPARATELY (no raw concatenation);
%    - HGA is epoched per movie and each movie's epochs are baseline-normalized
%      WITHIN that movie (epochHGA, 'pooled' baseline of both conditions);
%    - the normalized epochs are then CONCATENATED across movies along the trial
%      dimension, per channel, and the mean / SEM / contrast + cluster test are
%      computed on the POOLED epoch set. Equal event weighting; each movie keeps
%      its own baseline.
%
%  Same caveat as the single-movie script: this is the RAW contrast and does NOT
%  correct for fixation overlap. The settled version is the Unfold pipeline
%  (unfold_cascade_face.m).
%
%  Requires: BioSig (sload), Signal Processing TB.
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  epochHGA, selectContactsByAnatomy, matchRerefLabels. Add ieeg/ to the path.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
faceDir  = 'D:\Data\eyetracking_data\face_fix';
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_face';

%% Settings -----------------------------------------------------------------
subID       = 'NY969';
block       = 2;
movies      = [1 2 3];            % POOL these movies (vector)        
referencing = 'bipolar';     %  'monopolar' | 'median' (CMR) | 'bipolar' | 'laplacian'
wmRefMap    = {};          % {shank, WMcontact}; auto-built from coordFile if left empty
applyNotch  = true;
closeFigures= true;

% --- contact selection BY ANATOMY, not by shank ---------------------------
anatTargets    = {'HPC','PHG','ENT','AMY', 'FUS'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';
coordFile      = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

% --- epoching -------------------------------------------------------------
epochWin    = [-0.5 1.5];
baseWin     = [-0.3 -0.05];

% --- HGA extraction -------------------------------------------------------
hgaFreqs    = 70:10:150;
filterDur   = 0.15;
bandNorm    = 'logz';

% --- epoch baseline normalization -----------------------------------------
baselineMode= 'pooled';           % within-movie pooled baseline (see header)

% --- fixation selection ---------------------------------------------------
ambiguousMode  = 'face';          % 'exclude' | 'face' | 'nonface'
requireInMovie = true;            % drop out-of-movie (time) AND off-image (in_movie_area) fixations
epochMode      = 'dwell';      % 'fixation' | 'dwell' : lock HGA to fixation onset, or to gaze-bout (dwell) onset
dwellRadiusPx  = 120;             % max gaze shift between fixations kept in one dwell
dwellMaxGapMs  = 150;             % max inter-fixation gap kept in one dwell

% --- stats ----------------------------------------------------------------
nPerm       = 1000;
clusterAlpha= 0.05;
minTrials   = 10;

taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
%taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block1-ECoG', subID));
if ~exist(outDir,'dir'), mkdir(outDir); end
poolTag = sprintf('b%d_m%s_%s_%s', block, strjoin(string(movies),'-'), referencing, epochMode);

%% ---- PASS 1: per movie, epoch + normalize within movie, pool epochs -----
FACE = {}; NON = {};                 % per-channel pooled epochs (nTrials x nTime)
channels = {}; keepIdx = []; srcLab = {}; anatT = table();
refLabels = {}; fs = []; win = []; tt = []; baseMask = [];
perMovie = struct('movie',{},'nFace',{},'nNon',{});

for mi = 1:numel(movies)
    movieNum = movies(mi);
    fprintf('\n===== movie %d =====\n', movieNum);

    [startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum);
    fprintf('window [%.1f, %.1f] s (%.1f s)\n', startSec, endSec, info.durationSec);

    edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
    %edfName = sprintf('%s_FilmFest_Block1&2&3.EDF', subID);
    edfPath = fullfile(taskDir, edfName);
    if exist(edfPath,'file') ~= 2
        hits = dir(fullfile(taskDir, '**', edfName));
        if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
        assert(~isempty(hits), 'EDF not found: %s', edfName);
        edfPath = fullfile(hits(1).folder, hits(1).name);
    end

    D = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
    fs = D.fs;
    if strcmpi(referencing,'wmref') && isempty(wmRefMap)
        wmRefMap = buildWmRefMap(coordFile, 'Labels', D.labels, 'Verbose', false);
    end
    [data, labels] = ieeg_reref(D.data, D.labels, referencing, wmRefMap);

    % --- contact selection: once on the first movie, then reused ---
    if isempty(channels)
        [wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
            'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, 'Hemisphere', anatHemi);
        assert(~isempty(wantRaw), 'No contacts matched the anatomical criteria.');
        [keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
        assert(~isempty(channels), 'No re-referenced channels matched the selection.');
        refLabels = labels;
        win = round(epochWin(1)*fs) : round(epochWin(2)*fs);
        tt  = win / fs; nT = numel(win);
        baseMask = tt >= baseWin(1) & tt <= baseWin(2);
        assert(any(baseMask), 'baseWin does not overlap epochWin.');
        FACE = repmat({zeros(0,nT)}, 1, numel(channels));
        NON  = repmat({zeros(0,nT)}, 1, numel(channels));
        fprintf('Anatomy -> %d raw contacts -> %d channels under "%s".\n', ...
            numel(wantRaw), numel(channels), referencing);
    else
        assert(isequal(labels, refLabels), ...
            'movie %d has a different montage from the first movie; cannot pool.', movieNum);
    end

    % --- fixations for this movie ---
    facePath = fullfile(faceDir, sprintf('%s_movie_block_%d_movie_%d_face.csv', subID, block, movieNum));
    assert(exist(facePath,'file')==2, 'face file not found: %s', facePath);
    F = readtable(facePath);
    onFace = logical(F.on_face); amb = logical(F.ambiguous); keepF = true(height(F),1);
    switch lower(ambiguousMode)
        case 'exclude', keepF = keepF & ~amb;
        case 'face',    onFace(amb) = true;
        case 'nonface', onFace(amb) = false;
        otherwise, error('ambiguousMode must be exclude, face, or nonface.');
    end
    if requireInMovie
        assert(ismember('in_movie', F.Properties.VariableNames), ...
            'requireInMovie is set but %s has no in_movie column.', facePath);
        keepF = keepF & logical(F.in_movie);
        if ismember('in_movie_area', F.Properties.VariableNames)   % off-image (letterbox/off-screen)
            keepF = keepF & logical(F.in_movie_area);
        end
    end

    onsetTobiiUs = median(double(F.start_tobii_us) - F.onset_s*1e6);
    edfSec = tobiiToEDF(double(F.start_tobii_us), startSec, onsetTobiiUs, fs);
    locIdx = round((edfSec - D.t(1)) * fs) + 1;
    if strcmpi(epochMode,'dwell')
        % group consecutive same-condition, spatially-close fixations into a
        % gaze bout; the event is the FIRST fixation onset of the bout.
        kk = find(keepF); [~,so] = sort(locIdx(kk)); kk = kk(so);
        on = locIdx(kk); du = round(double(F.dur_ms(kk))/1000*fs); lab = double(onFace(kk));
        xx = double(F.x(kk)); yy = double(F.y(kk));
        maxGapS = round(dwellMaxGapMs/1000*fs);
        faceIdx = []; nonIdx = []; i0 = 1; nkk = numel(kk);
        while i0 <= nkk
            j = i0;
            while j+1 <= nkk
                gap = on(j+1) - (on(j)+du(j));
                near = hypot(xx(j+1)-xx(j), yy(j+1)-yy(j)) <= dwellRadiusPx;
                if lab(j+1)==lab(i0) && near && gap>=0 && gap<=maxGapS, j=j+1; else, break; end
            end
            if lab(i0)==1, faceIdx(end+1,1)=on(i0); else, nonIdx(end+1,1)=on(i0); end %#ok<AGROW>
            i0 = j+1;
        end
        fprintf('dwells: %d face, %d non (from %d fixations)\n', numel(faceIdx), numel(nonIdx), nkk);
    else
        faceIdx = locIdx(keepF & onFace);
        nonIdx  = locIdx(keepF & ~onFace);
        fprintf('fixations: %d on-face, %d non-face\n', numel(faceIdx), numel(nonIdx));
    end
    perMovie(mi) = struct('movie',movieNum,'nFace',numel(faceIdx),'nNon',numel(nonIdx));

    % --- HGA + epoch per channel, append to the pooled set ---
    for kc = 1:numel(channels)
        sig = data(keepIdx(kc), :);
        if all(~isfinite(sig)), continue; end
        hga = computeHGA(sig, fs, 'freqs', hgaFreqs, 'filterDur', filterDur, 'bandNorm', bandNorm);
        [faceEp, nonEp] = epochHGA(hga, faceIdx, nonIdx, win, baseMask, baselineMode);
        FACE{kc} = [FACE{kc}; faceEp];   %#ok<AGROW>  normalized within THIS movie
        NON{kc}  = [NON{kc};  nonEp];    %#ok<AGROW>
    end
end
assert(~isempty(channels), 'No movies processed.');
nFaceTot = sum([perMovie.nFace]); nNonTot = sum([perMovie.nNon]);
fprintf('\nPOOLED: %d on-face, %d non-face fixations across %d movie(s)\n', ...
    nFaceTot, nNonTot, numel(movies));

%% ---- PASS 2: contrast + cluster test on the POOLED epochs ----------------
results = struct('channel',{},'tt',{},'faceMean',{},'faceSem',{}, ...
    'nonMean',{},'nonSem',{},'diff',{},'clusters',{},'nFace',{},'nNon',{}, ...
    'srcContacts',{},'anatGroup',{},'anatStr',{});

for kc = 1:numel(channels)
    faceEp = FACE{kc}; nonEp = NON{kc};

    % anatomy behind this channel (both members, for bipolar)
    src = srcLab{kc};
    ar  = anatT(ismember(anatT.label, src), :);
    if isempty(ar), anatGroup = ''; anatStr = '';
    else
        anatGroup = strjoin(unique(ar.group)', '/');
        anatStr   = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ar.label{i}, ar.region{i}, ar.pct(i)), ...
            1:height(ar), 'UniformOutput', false), ' | ');
    end

    if size(faceEp,1) < minTrials || size(nonEp,1) < minTrials
        warning('Channel "%s": too few pooled epochs (face=%d, non=%d) - skipping', ...
            channels{kc}, size(faceEp,1), size(nonEp,1));
        continue
    end

    faceMean = mean(faceEp,1); faceSem = std(faceEp,0,1)/sqrt(size(faceEp,1));
    nonMean  = mean(nonEp,1);  nonSem  = std(nonEp,0,1)/sqrt(size(nonEp,1));
    dff      = faceMean - nonMean;
    cl = clusterPermTest(faceEp, nonEp, nPerm, clusterAlpha);
    nSig = sum([cl.p] < 0.05);
    fprintf('%-10s [%-4s] face n=%d, non n=%d - %d sig cluster(s)\n', ...
        channels{kc}, anatGroup, size(faceEp,1), size(nonEp,1), nSig);

    results(end+1) = struct('channel',channels{kc},'tt',tt,'faceMean',faceMean, ...
        'faceSem',faceSem,'nonMean',nonMean,'nonSem',nonSem,'diff',dff, ...
        'clusters',cl,'nFace',size(faceEp,1),'nNon',size(nonEp,1), ...
        'srcContacts',{src},'anatGroup',anatGroup,'anatStr',anatStr); %#ok<SAGROW>

    fh = plotHGAContrast(channels{kc}, subID, poolTag, referencing, ...
        tt, faceMean, faceSem, nonMean, nonSem, dff, cl, outDir, anatStr, ambiguousMode);
    if closeFigures, close(fh); end
end
assert(~isempty(results), 'No channel produced a usable contrast.');

%% Save ---------------------------------------------------------------------
outMat = fullfile(outDir, sprintf('%s_%s_hga_face_pooled_amb-%s.mat', subID, poolTag, lower(ambiguousMode)));
save(outMat, 'results','channels','srcLab','anatT','referencing', ...
    'anatTargets','anatPctThr','anatRequireTop','anatHemi', ...
    'ambiguousMode','requireInMovie','movies','perMovie','nFaceTot','nNonTot', ...
    'epochWin','baseWin','hgaFreqs','filterDur','bandNorm','baselineMode', ...
    'nPerm','clusterAlpha');
fprintf('Saved -> %s\n', outMat);

%% ======================= local functions ================================
function cl = clusterPermTest(A, B, nPerm, alpha)
nA = size(A,1); nB = size(B,1); allD = [A; B];
tThr = tinv(1 - alpha/2, nA + nB - 2);
tObs = twoSampleT(A, B);
obs  = findClusters(tObs, tThr);
if isempty(obs), cl = struct('range',{},'mass',{},'p',{}); return; end
nullMax = zeros(nPerm,1);
for pI = 1:nPerm
    idx = randperm(nA + nB);
    pa = allD(idx(1:nA), :); pb = allD(idx(nA+1:end), :);
    c = findClusters(twoSampleT(pa, pb), tThr);
    if isempty(c), nullMax(pI) = 0; else, nullMax(pI) = max(abs([c.mass])); end
end
cl = obs;
for i = 1:numel(cl)
    cl(i).p = (sum(nullMax >= abs(cl(i).mass)) + 1) / (nPerm + 1);
end
end

function t = twoSampleT(A, B)
mA = mean(A,1); mB = mean(B,1);
vA = var(A,0,1); vB = var(B,0,1); nA = size(A,1); nB = size(B,1);
sp = sqrt(vA/nA + vB/nB);
t = (mA - mB) ./ sp; t(sp==0) = 0;
end

function c = findClusters(t, thr)
supra = abs(t) > thr; c = struct('range',{},'mass',{},'p',{});
i = 1; n = numel(t);
while i <= n
    if supra(i)
        j = i; while j <= n && supra(j), j = j + 1; end
        c(end+1) = struct('range',[i j-1],'mass',sum(t(i:j-1)),'p',NaN); %#ok<AGROW>
        i = j;
    else, i = i + 1; end
end
end

function fh = plotHGAContrast(ch, subID, poolTag, ref, tt, fM, fS, nM, nS, dff, cl, outDir, anatStr, ambMode)
unitStr = 'z (SD of pooled baseline)';
fh = figure('Color','w','Position',[110 110 950 760], 'Name', sprintf('%s %s HGA face', subID, ch));
ax1 = subplot(2,1,1); hold on;
shaded(tt, fM, fS, [0.80 0.20 0.20]); shaded(tt, nM, nS, [0.20 0.40 0.75]);
hf = plot(tt, fM, 'Color',[0.80 0.20 0.20], 'LineWidth',1.6);
hn = plot(tt, nM, 'Color',[0.20 0.40 0.75], 'LineWidth',1.6);
xline(0,'k--'); grid on; ylabel(['HGA (' unitStr ')']);
legend([hf hn], {'on-face','non-face'}, 'Location','best');
title({sprintf('%s %s - %s (%s) - HGA 70-150 Hz at fixation onset (pooled)', ...
        subID, poolTag, ch, ref), anatStr}, 'Interpreter','none');
ax2 = subplot(2,1,2); hold on;
plot(tt, dff, 'k', 'LineWidth',1.6); xline(0,'k--'); yline(0,'-','Color',[.7 .7 .7]);
yl = ylim;
for i = 1:numel(cl)
    if cl(i).p < 0.05
        r = cl(i).range; xr = tt(r(1):r(2));
        patch([xr fliplr(xr)], [repmat(yl(1),1,numel(xr)) repmat(yl(2),1,numel(xr))], ...
            [1 0.85 0.2], 'FaceAlpha',0.3, 'EdgeColor','none');
        text(mean(xr), yl(2)*0.9, sprintf('p=%.3f',cl(i).p), 'HorizontalAlignment','center');
    end
end
grid on; ylabel(['\Delta HGA (' unitStr ')']); xlabel('time from fixation onset (s)');
title(sprintf(['Contrast: on-face minus non-face (ambiguous: %s; ' ...
    'shaded = significant cluster, uncorrected for overlap)'], lower(ambMode)));
linkaxes([ax1 ax2],'x'); xlim([tt(1) tt(end)]);
png = fullfile(outDir, sprintf('%s_%s_%s_hga_face.png', subID, poolTag, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function shaded(t, m, e, c)
t=t(:)'; m=m(:)'; e=e(:)';
fill([t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha',0.15, 'EdgeColor','none', 'HandleVisibility','off');
end
