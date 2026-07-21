%% HGA at the FIRST FIXATION AFTER A SCENE CUT: face vs non-face
%
%  WHY THIS DESIGN
%  Two problems with contrasting all fixations:
%
%  1. In close-up scenes the whole screen is a face, so "non-face" fixations
%     are whatever few pixels are not face. The two conditions then differ in
%     eccentricity, surrounding content, and scene type, not just in whether
%     a face was foveated.
%
%  2. Fixations on faces cluster in time, so the previous fixation was often
%     also on a face and its response contaminates the baseline. Modelling
%     the previous fixation (prevIsFace) did not resolve this.
%
%  Taking only the FIRST fixation after a scene cut addresses both. The cut
%  is a genuine stimulus onset, the closest thing a movie has to the discrete
%  presentations used in the studies that established amygdala face
%  responses. It also breaks the carry-over chain: the preceding fixation was
%  in a different scene.
%
%  THE CUT IS A SELECTION CRITERION, NOT AN EVENT.
%  This script is fixation-locked. Cuts are used only to choose which
%  fixations enter the analysis. Nothing here is locked to or modelled on the
%  cut itself.
%
%  ############ THE N PROBLEM, READ THIS FIRST ############
%  There are 132 cuts across NY961 block 2 movies 1-3. After filtering to
%  hard cuts with adequate shot duration, expect roughly 30 face and 55
%  non-face trials. That is FEWER than the all-fixation analysis on movie 2
%  alone.
%
%  So: better trials, far fewer of them. This script uses simple epoching
%  rather than deconvolution, because deconvolution needs trials this design
%  does not have, and because the cut already breaks the overlap chain that
%  deconvolution existed to handle.
%
%  This is the analysis to scale ACROSS SUBJECTS. Many subjects have movies
%  2 and 3 labelled; ~130 cuts per subject becomes properly powered. Within
%  one subject it is a preview.
%  ########################################################
%
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  epochHGA, selectContactsByAnatomy, matchRerefLabels.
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
cutDir   = 'D:\Data\eyetracking_data\scene_cuts';   % updated_block_<B>_movie_<M>.csv
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_cutfix';

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
movies      = [1 2 3];
referencing = 'bipolar';
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';

% --- CUT FILTERS ----------------------------------------------------------
% Each filter buys cleaner trials and costs N. The script prints the full
% funnel so you can see exactly what each one removed before interpreting
% anything. Observed counts for NY961 b2 movies 1-3:
%     all cuts              132
%     hard cuts only        106
%     + shot >= 1.0 s        87
%     + scene change only    35   <- probably too few
cutTypes      = {'cut'};          % {} = accept all. Fades and zooms are not
                                  % instantaneous onsets, so 'cut' only is the
                                  % principled choice.
sceneCatOnly  = {};               % {'scene change'} restricts to full scene
                                  % changes (a bigger perceptual reset than a
                                  % continuity cut within one scene). Costs
                                  % ~60% of the remaining trials. Empty =
                                  % keep both categories.
minShotDur    = 1.0;              % s. A shot shorter than this may end before
                                  % the fixation does.
dropFirstShot = true;             % start_time == 0 is the movie onset, not a
                                  % cut. Exclude it.

% --- FIXATION SELECTION RELATIVE TO THE CUT -------------------------------
minLatency  = 0.10;   % s. A fixation starting sooner than this was programmed
                      % BEFORE the cut, so the eyes landed there for reasons
                      % unrelated to the new scene.
maxLatency  = 1.00;   % s. Later than this and the "first fixation after the
                      % cut" is really a mid-scene fixation.
                      %
                      % KEEP maxLatency <= minShotDur. Otherwise two nearby
                      % cuts can have overlapping search windows and pick the
                      % same fixation. unique() catches the duplicate, but the
                      % trial then belongs ambiguously to two cuts. With
                      % minShotDur=1.0 and maxLatency=1.0 the windows at most
                      % touch.
oneFixPerCut = true;  % keep only the first qualifying fixation per cut

% --- epoching -------------------------------------------------------------
epochWin    = [-0.3 0.6];
baseWin     = [-0.3 -0.05];   % NOTE: with cut-selected trials this window
                              % falls near the cut itself, so it is not a
                              % neutral pre-stimulus period. It is a COMMON
                              % reference across both conditions, which is
                              % what the contrast needs, but do not read the
                              % absolute level as meaningful.

% --- HGA ------------------------------------------------------------------
hgaFreqs    = 70:10:150;
filterDur   = 0.15;
bandNorm    = 'logz';

% --- fixation labels ------------------------------------------------------
ambiguousMode  = 'face';
requireInMovie = true;
fixationOnsetShiftEyeSamples = 3;
eyeTrackerFsHz               = 120;

% --- stats ----------------------------------------------------------------
nPerm        = 1000;
clusterAlpha = 0.05;
minTrials    = 10;

if ~exist(outDir,'dir'), mkdir(outDir); end
assert(maxLatency <= minShotDur, ...
    ['maxLatency (%.2f s) must be <= minShotDur (%.2f s), or two nearby ' ...
     'cuts can compete for the same fixation.'], maxLatency, minShotDur);
taskDir   = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
coordFile = fullfile(baseDir, subID, 'anatomy', 'coordinates.xlsx');

%% ==========================================================================
%  Per movie: HGA + cut-selected fixations
%  =========================================================================
FACE = []; NONF = [];        % pooled epochs, filled per channel later
MV   = struct('movieNum',{},'hga',{},'faceIdx',{},'nonIdx',{}, ...
              'fs',{},'channels',{},'anatT',{},'srcLab',{},'keepIdx',{});
funnel = struct('movie',{},'allCuts',{},'typeOK',{},'durOK',{},'sceneOK',{}, ...
                'withFix',{},'nFace',{},'nNon',{});

for mi = 1:numel(movies)
    movieNum = movies(mi);
    fprintf('\n===== movie %d =====\n', movieNum);

    [startSec, endSec, mInfo] = loadMovieWindow(timesDir, subID, block, movieNum);
    fprintf('window [%.1f, %.1f] s (%.1f s)\n', startSec, endSec, mInfo.durationSec);

    edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
    edfPath = fullfile(taskDir, edfName);
    if exist(edfPath,'file') ~= 2
        hits = dir(fullfile(taskDir, '**', edfName));
        if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
        assert(~isempty(hits), 'EDF not found: %s', edfName);
        edfPath = fullfile(hits(1).folder, hits(1).name);
    end

    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
    fs = D.fs;
    [data, labels] = ieeg_reref(D.data, D.labels, referencing);

    [wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
        'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
        'Hemisphere', anatHemi, 'Verbose', false);
    [keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
    assert(~isempty(channels), 'No channels matched.');

    % ---- HGA per channel ----
    nCh = numel(channels);
    HGA = nan(nCh, size(data,2));
    for kc = 1:nCh
        sig = data(keepIdx(kc), :);
        if all(~isfinite(sig)), continue; end
        HGA(kc,:) = computeHGA(sig, fs, 'freqs', hgaFreqs, ...
            'filterDur', filterDur, 'bandNorm', bandNorm);
    end

    % ---- scene cuts ----
    cutFile = fullfile(cutDir, sprintf('updated_block_%d_movie_%d.csv', block, movieNum));
    assert(exist(cutFile,'file')==2, 'cut file not found: %s', cutFile);
    C = readtable(cutFile);

    cutT   = double(C.start_time);
    shotD  = double(C.shot_duration);
    ctype  = lower(strtrim(getCol(C, 'cut_type')));
    scat   = lower(strtrim(getCol(C, 'scene_category')));

    nAll = numel(cutT);
    keepC = true(nAll,1);
    if dropFirstShot, keepC = keepC & cutT > 0; end
    nType = sum(keepC);
    if ~isempty(cutTypes)
        keepC = keepC & ismember(ctype, lower(cutTypes));
    end
    nTypeOK = sum(keepC);
    keepC = keepC & shotD >= minShotDur;
    nDurOK = sum(keepC);
    if ~isempty(sceneCatOnly)
        keepC = keepC & ismember(scat, lower(sceneCatOnly));
    end
    nSceneOK = sum(keepC);

    cutT = sort(cutT(keepC));
    fprintf('cuts: %d total -> %d after type -> %d after duration -> %d final\n', ...
        nAll, nTypeOK, nDurOK, nSceneOK);

    % ---- fixations ----
    faceStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
    facePath = fullfile(faceDir, [faceStem '_face.csv']);
    assert(exist(facePath,'file')==2, 'face file not found: %s', facePath);
    F = readtable(facePath);
    [~, ord] = sort(double(F.start_tobii_us)); F = F(ord,:);

    onFace = logical(F.on_face); amb = logical(F.ambiguous);
    keepF  = true(height(F),1);
    switch lower(ambiguousMode)
        case 'exclude', keepF = keepF & ~amb;
        case 'face',    onFace(amb) = true;
        case 'nonface', onFace(amb) = false;
        otherwise, error('ambiguousMode must be exclude, face, or nonface.');
    end
    if requireInMovie && ismember('in_movie', F.Properties.VariableNames)
        keepF = keepF & logical(F.in_movie);
    end

    % onset_s is seconds from movie onset, the SAME clock as the cut file's
    % start_time. Verified: cut files span 0 to the movie duration.
    fixT = double(F.onset_s);

    % ---- match each cut to its first qualifying fixation ----
    % A fixation qualifies if it starts between minLatency and maxLatency
    % after the cut. Both bounds matter: too early means it was programmed
    % before the cut, too late means it is a mid-scene fixation.
    selIdx = [];                      % row indices into F
    latSel = [];
    for c = 1:numel(cutT)
        cand = find(keepF & fixT >= cutT(c) + minLatency ...
                          & fixT <= cutT(c) + maxLatency);
        if isempty(cand), continue; end
        if oneFixPerCut
            [~, w] = min(fixT(cand) - cutT(c));
            cand = cand(w);
        end
        selIdx = [selIdx; cand(:)];   %#ok<AGROW>
        latSel = [latSel; fixT(cand) - cutT(c)]; %#ok<AGROW>
    end
    selIdx = unique(selIdx, 'stable');
    fprintf('cuts with a qualifying fixation: %d of %d (median latency %.0f ms)\n', ...
        numel(selIdx), numel(cutT), 1000*median(latSel));

    % ---- to EDF samples ----
    tStartUs     = double(F.start_tobii_us);
    onsetTobiiUs = median(tStartUs - F.onset_s*1e6);
    edfSec = tobiiToEDF(tStartUs, startSec, onsetTobiiUs, fs);
    locIdx = round((edfSec - D.t(1)) * fs) + 1;
    locIdx = locIdx + round(fixationOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));

    isSel = false(height(F),1); isSel(selIdx) = true;
    faceSel = isSel &  onFace;
    nonSel  = isSel & ~onFace;

    fprintf('selected: %d on-face, %d non-face\n', sum(faceSel), sum(nonSel));

    funnel(end+1) = struct('movie',movieNum,'allCuts',nAll,'typeOK',nTypeOK, ...
        'durOK',nDurOK,'sceneOK',nSceneOK,'withFix',numel(selIdx), ...
        'nFace',sum(faceSel),'nNon',sum(nonSel)); %#ok<SAGROW>

    MV(end+1) = struct('movieNum',movieNum,'hga',HGA, ...
        'faceIdx',locIdx(faceSel),'nonIdx',locIdx(nonSel), ...
        'fs',fs,'channels',{channels},'anatT',anatT,'srcLab',{srcLab}, ...
        'keepIdx',keepIdx); %#ok<SAGROW>
end

fs       = MV(1).fs;
channels = MV(1).channels;
anatT    = MV(1).anatT;
srcLab   = MV(1).srcLab;

%% Funnel report ------------------------------------------------------------
fprintf('\n===================== TRIAL FUNNEL =====================\n');
fprintf('%-6s %7s %7s %7s %8s %8s %6s %6s\n', ...
    'movie','cuts','type','dur','scene','w/ fix','face','non');
for i = 1:numel(funnel)
    f = funnel(i);
    fprintf('%-6d %7d %7d %7d %8d %8d %6d %6d\n', ...
        f.movie, f.allCuts, f.typeOK, f.durOK, f.sceneOK, f.withFix, f.nFace, f.nNon);
end
nFaceTot = sum([funnel.nFace]); nNonTot = sum([funnel.nNon]);
fprintf('%-6s %7d %7d %7d %8d %8d %6d %6d\n', 'TOTAL', ...
    sum([funnel.allCuts]), sum([funnel.typeOK]), sum([funnel.durOK]), ...
    sum([funnel.sceneOK]), sum([funnel.withFix]), nFaceTot, nNonTot);
fprintf('========================================================\n');
if nFaceTot < 30
    warning(['Only %d on-face trials. This is a preview, not a test. ' ...
             'Loosen the cut filters or pool across subjects.'], nFaceTot);
end

%% Epoch window -------------------------------------------------------------
win = round(epochWin(1)*fs) : round(epochWin(2)*fs);
tt  = win / fs;
baseMask = tt >= baseWin(1) & tt <= baseWin(2);
assert(any(baseMask), 'baseWin does not overlap epochWin.');

%% Per-channel, pooling epochs across movies --------------------------------
% Movies are pooled at the EPOCH level, not by averaging per-movie results:
% at these counts a per-movie fit would be too noisy to average sensibly.
% Each movie contributes its own pooled baseline so between-movie level
% differences do not leak into the contrast.
results = struct('channel',{},'anatStr',{},'tt',{},'faceMean',{},'faceSem',{}, ...
    'nonMean',{},'nonSem',{},'diff',{},'clusters',{},'nFace',{},'nNon',{});

for kc = 1:numel(channels)
    faceAll = []; nonAll = [];
    for mi = 1:numel(MV)
        hga = MV(mi).hga(kc,:);
        if all(~isfinite(hga)), continue; end
        [fE, nE] = epochHGA(hga, MV(mi).faceIdx, MV(mi).nonIdx, win, baseMask, 'pooled');
        faceAll = [faceAll; fE];  %#ok<AGROW>
        nonAll  = [nonAll;  nE];  %#ok<AGROW>
    end

    if size(faceAll,1) < minTrials || size(nonAll,1) < minTrials
        warning('Channel "%s": too few epochs (face=%d, non=%d) - skipping', ...
            channels{kc}, size(faceAll,1), size(nonAll,1));
        continue
    end

    ar = anatT(ismember(anatT.label, srcLab{kc}), :);
    if isempty(ar), anatStr = '';
    else
        anatStr = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    faceMean = mean(faceAll,1); faceSem = std(faceAll,0,1)/sqrt(size(faceAll,1));
    nonMean  = mean(nonAll,1);  nonSem  = std(nonAll,0,1)/sqrt(size(nonAll,1));
    dff = faceMean - nonMean;

    cl = clusterPermTest(faceAll, nonAll, nPerm, clusterAlpha);
    nSig = sum([cl.p] < 0.05);
    fprintf('%-10s face n=%d, non n=%d - %d significant cluster(s)\n', ...
        channels{kc}, size(faceAll,1), size(nonAll,1), nSig);

    results(end+1) = struct('channel',channels{kc},'anatStr',anatStr,'tt',tt, ...
        'faceMean',faceMean,'faceSem',faceSem,'nonMean',nonMean,'nonSem',nonSem, ...
        'diff',dff,'clusters',cl,'nFace',size(faceAll,1),'nNon',size(nonAll,1)); %#ok<SAGROW>
end

assert(~isempty(results), 'No channel produced a usable contrast.');

%% Figure -------------------------------------------------------------------
nCh = numel(results); nCol = 3; nRow = ceil(nCh/nCol);
figure('Color','w','Position',[40 40 470*nCol 320*nRow]);
tl = tiledlayout(nRow, nCol, 'TileSpacing','compact','Padding','compact');
for i = 1:nCh
    ax = nexttile(tl); hold(ax,'on');
    r = results(i);
    shadedBand(ax, r.tt, r.faceMean, r.faceSem, [0.80 0.20 0.20]);
    shadedBand(ax, r.tt, r.nonMean,  r.nonSem,  [0.20 0.40 0.75]);
    hf = plot(ax, r.tt, r.faceMean, 'Color',[0.80 0.20 0.20], 'LineWidth',1.6);
    hn = plot(ax, r.tt, r.nonMean,  'Color',[0.20 0.40 0.75], 'LineWidth',1.6);
    yl = ylim(ax);
    for k = 1:numel(r.clusters)
        if r.clusters(k).p < 0.05
            rr = r.clusters(k).range; xr = r.tt(rr(1):rr(2));
            patch(ax, [xr fliplr(xr)], ...
                [repmat(yl(1),1,numel(xr)) repmat(yl(2),1,numel(xr))], ...
                [1 0.85 0.2], 'FaceAlpha',0.3, 'EdgeColor','none', ...
                'HandleVisibility','off');
        end
    end
    xline(ax,0,'k--'); yline(ax,0,'-','Color',[.8 .8 .8]);
    grid(ax,'on');
    title(ax, sprintf('%s  (n=%d/%d)', r.channel, r.nFace, r.nNon), 'Interpreter','none');
    if i == 1, legend(ax, [hf hn], {'on-face','non-face'}, 'Location','best','FontSize',7); end
end
xlabel(tl, 'time from fixation onset (s)');
ylabel(tl, 'HGA (z, pooled baseline)');
title(tl, {sprintf('%s b%d movies %s - FIRST FIXATION AFTER A CUT, %s', ...
        subID, block, mat2str(movies), referencing), ...
        sprintf('cuts: %s | shot>=%.1fs | latency %.0f-%.0f ms | n_{face}=%d n_{non}=%d', ...
        ternaryStr(isempty(cutTypes),'all',strjoin(cutTypes,',')), minShotDur, ...
        1000*minLatency, 1000*maxLatency, nFaceTot, nNonTot)}, ...
    'Interpreter','tex');

stem = sprintf('%s_b%d_m%s_cutfix_face', subID, block, strjoin(string(movies),'-'));
png = fullfile(outDir, [stem '.png']);
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
fprintf('Figure -> %s\n', png);

save(fullfile(outDir, [stem '.mat']), 'results','funnel','channels','anatT', ...
    'srcLab','referencing','movies','cutTypes','sceneCatOnly','minShotDur', ...
    'minLatency','maxLatency','oneFixPerCut','epochWin','baseWin', ...
    'hgaFreqs','filterDur','bandNorm','ambiguousMode','nFaceTot','nNonTot');
fprintf('Saved -> %s\n', fullfile(outDir, [stem '.mat']));

%% ======================= local functions ================================
function v = getCol(T, name)
% Return a cellstr column, or empty strings if the column is absent.
if ismember(name, T.Properties.VariableNames)
    c = T.(name);
    if isnumeric(c), v = repmat({''}, height(T), 1);
    else, v = cellstr(string(c)); end
else
    v = repmat({''}, height(T), 1);
end
end

function cl = clusterPermTest(A, B, nPerm, alpha)
nA = size(A,1); nB = size(B,1); allD = [A; B];
tThr = tinv(1 - alpha/2, nA + nB - 2);
obs  = findClusters(twoSampleT(A, B), tThr);
if isempty(obs), cl = struct('range',{},'mass',{},'p',{}); return; end
nullMax = zeros(nPerm,1);
for pI = 1:nPerm
    idx = randperm(nA + nB);
    c = findClusters(twoSampleT(allD(idx(1:nA),:), allD(idx(nA+1:end),:)), tThr);
    if isempty(c), nullMax(pI) = 0; else, nullMax(pI) = max(abs([c.mass])); end
end
cl = obs;
for i = 1:numel(cl)
    cl(i).p = (sum(nullMax >= abs(cl(i).mass)) + 1) / (nPerm + 1);
end
end

function t = twoSampleT(A, B)
mA = mean(A,1); mB = mean(B,1);
sp = sqrt(var(A,0,1)/size(A,1) + var(B,0,1)/size(B,1));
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

function shadedBand(ax, t, m, e, c)
fill(ax, [t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha',0.15, ...
    'EdgeColor','none', 'HandleVisibility','off');
end

function s = ternaryStr(c,a,b), if c, s=a; else, s=b; end, end
