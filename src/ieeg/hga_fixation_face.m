%% High-gamma activity (HGA) locked to FIXATION onset: face vs non-face
%
%  For contacts selected BY ANATOMY (not by shank letter), computes broadband
%  high-gamma power (70-150 Hz, multi-band) locked to fixation onset, split by
%  whether the fixation landed on a face. Produces, per channel:
%    - HGA time course for face and non-face fixations (mean +/- SEM)
%    - the face - nonface CONTRAST with cluster-based permutation significance
%
%  The contrast is the point: both conditions share the same fixation/saccade
%  statistics, so the difference cancels oculomotor/rhythmic confounds that a
%  single-condition average cannot.
%
%  CAVEAT, read this before interpreting results
%  ---------------------------------------------
%  This is the RAW contrast. It does NOT correct for overlap between adjacent
%  fixations. If face and non-face fixations differ in duration or in the
%  preceding-saccade interval, part of the difference here can be overlap from
%  the neighbouring fixation rather than face processing. The cluster test
%  will return a significant cluster either way.
%
%  Treat this script as the first look. The settled version of the contrast
%  belongs in the Unfold deconvolution pipeline with
%      y ~ 1 + condition + spl(isiPre, 5)
%  which partials out the interval difference. See NY961_NEWCHAT_README.md
%  section 8.
%
%  Face labels come from categorizeFixationsFace (_face.csv): on_face,
%  ambiguous, in_movie, start_tobii_us, onset_s. Borderline fixations are
%  routed by ambiguousMode (see Settings).
%
%  Requires: BioSig (sload), Signal Processing TB.
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  epochHGA, selectContactsByAnatomy, matchRerefLabels. Add ieeg/ to the path.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Paths --------------------------------------------------------------------
% Paths come first because the anatomy settings below need baseDir.
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
faceDir  = 'D:\Data\eyetracking_data\face_fix';
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_face';

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
movieNum    = [1 2 3];
referencing = 'bipolar';              % 'monopolar' | 'median' (CMR) | 'bipolar' | 'laplacian'
                                     % CMR is primary per the reference-scheme
                                     % decision in NY961_saccade_theta_HANDOFF.
applyNotch  = true;
closeFigures= true;

% --- contact selection BY ANATOMY, not by shank ---------------------------
% Shanks cross structures. On NY961 shank B runs hippocampus (B1-B4), then
% ventricle (B5), white matter (B6-B13), then middle temporal cortex (B14).
% Selecting by shank letter would analyze all 14 as if they were comparable.
anatTargets    = {'HPC','PHG','ENT','AMY'};  % or 'MTL' to add fusiform
anatPctThr     = 50;                 % min % of the contact inside the region.
                                     % Selection is identical at 30 and 50 on
                                     % NY961; 80 drops A1, B'4, D4.
anatRequireTop = true;               % region must be the LARGEST assignment
anatHemi       = 'both';             % 'both' | 'left' | 'right'
coordFile      = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

% --- epoching -------------------------------------------------------------
epochWin    = [-0.5 0.5];         % s around fixation onset (must cover baseWin)
baseWin     = [-0.3 -0.05];       % s, baseline. Widened from 150 to 250 ms:
                                  % at fs=2048 with filterDur=0.15 the envelope
                                  % is smoothed on a ~150 ms scale, so a 150 ms
                                  % baseline was close to one effective sample.

% --- HGA extraction (see computeHGA) --------------------------------------
hgaFreqs    = 70:10:150;          % sub-band edges, 10 Hz wide
filterDur   = 0.15;               % FIR length in SECONDS, scales with fs so
                                  % effective bandwidth is constant across
                                  % recordings with different sample rates
bandNorm    = 'logz';             % per-band 1/f correction: log then z-score.
                                  % Log first because envelope amplitude is
                                  % roughly log-normal; plain z lets rare
                                  % transients inflate the SD.
                                  % ('logz'|'zscore'|'mean'|'db')

% --- epoch baseline normalization (see epochHGA) --------------------------
baselineMode= 'pooled';           % 'pooled' = one mu/sd from the baseline
                                  % samples of BOTH conditions. Per-condition
                                  % or per-trial normalization would remove a
                                  % real baseline difference and bias the
                                  % contrast. ('pooled'|'pertrial')

% --- fixation selection ---------------------------------------------------
ambiguousMode = 'face';           % how to route borderline on/off-face fixations:
                                  %   'exclude' drop them (most conservative)
                                  %   'face'    count them as on-face
                                  %   'nonface' count them as non-face
                                  % 'face' is the inclusive choice: it raises N
                                  % but dilutes the face condition with
                                  % uncertain trials, so a null under 'face'
                                  % is weaker evidence than a null under
                                  % 'exclude'. If an effect appears, re-run
                                  % with 'exclude' to confirm it is not
                                  % carried by the borderline trials.
requireInMovie = true;            % keep only fixations inside the movie frame

% --- stats ----------------------------------------------------------------
nPerm       = 1000;               % permutations for the cluster test
clusterAlpha= 0.05;               % cluster-forming threshold (per-timepoint)
minTrials   = 10;                 % minimum clean epochs per condition

eyeSubID    = subID;              % _face.csv id (usually same as subID)
faceStem    = sprintf('%s_movie_block_%d_movie_%d', eyeSubID, block, movieNum);

%% Movie window + EDF -------------------------------------------------------
taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));

[startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum);
fprintf('%s block %d movie %d: [%.1f, %.1f] s (%.1f s)\n', ...
    subID, block, movieNum, startSec, endSec, info.durationSec);

edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
edfPath = fullfile(taskDir, edfName);
if exist(edfPath,'file') ~= 2
    hits = dir(fullfile(taskDir, '**', edfName));
    if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
    assert(~isempty(hits), 'EDF not found: %s', edfName);
    edfPath = fullfile(hits(1).folder, hits(1).name);
end

% PadSec = 1 matters now. computeHGA NaNs filterDur seconds at each end of the
% trace (0.15 s here). The pad keeps that transient outside the movie window,
% so no real fixation loses its epoch to the filter edge.
D = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
fs = D.fs;
[data, labels] = ieeg_reref(D.data, D.labels, referencing);

% Contact selection by anatomy. selectContactsByAnatomy works on RAW contact
% labels because that is what the anatomy table describes; matchRerefLabels
% then carries the selection onto whatever ieeg_reref renamed them to.
% For bipolar it keeps a channel only when BOTH members are in the structure.
[wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
    'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
    'Hemisphere', anatHemi);
assert(~isempty(wantRaw), 'No contacts matched the anatomical criteria.');

[keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
assert(~isempty(channels), 'No re-referenced channels matched the selection.');
fprintf('Anatomy -> %d raw contacts -> %d channels under "%s".\n', ...
    numel(wantRaw), numel(channels), referencing);

%% Fixations (face labels) --------------------------------------------------
facePath = fullfile(faceDir, [faceStem '_face.csv']);
assert(exist(facePath,'file')==2, 'face file not found: %s', facePath);
F = readtable(facePath);
onFace = logical(F.on_face);
amb    = logical(F.ambiguous);
keepF  = true(height(F),1);

% Route the borderline fixations. Note that assigning them to a condition
% means OVERWRITING on_face for those rows, not just keeping them: an
% ambiguous fixation may have been labelled either way by the categorizer.
switch lower(ambiguousMode)
    case 'exclude'
        keepF = keepF & ~amb;
    case 'face'
        onFace(amb) = true;
    case 'nonface'
        onFace(amb) = false;
    otherwise
        error('ambiguousMode must be exclude, face, or nonface.');
end
nAmb = sum(amb);

if requireInMovie
    assert(ismember('in_movie', F.Properties.VariableNames), ...
        'requireInMovie is set but %s has no in_movie column.', facePath);
    keepF = keepF & logical(F.in_movie);
    % Also drop fixations off the movie image (letterbox bars / off-screen).
    % Present only in _face.csv from the current categorizeFixationsFace; older
    % files without the column fall back to the in_movie (time) filter alone.
    if ismember('in_movie_area', F.Properties.VariableNames)
        keepF = keepF & logical(F.in_movie_area);
    end
end

% movie-onset anchor from the face table: tobii_ts(1) == startSec (EDF)
onsetTobiiUs = median(double(F.start_tobii_us) - F.onset_s*1e6);
edfSec = tobiiToEDF(double(F.start_tobii_us), startSec, onsetTobiiUs, fs);
locIdx = round((edfSec - D.t(1)) * fs) + 1;

win  = round(epochWin(1)*fs) : round(epochWin(2)*fs);
nT   = numel(win); tt = win / fs;
baseMask = tt >= baseWin(1) & tt <= baseWin(2);
assert(any(baseMask), 'baseWin does not overlap epochWin.');

faceIdx = locIdx(keepF & onFace);
nonIdx  = locIdx(keepF & ~onFace);
switch lower(ambiguousMode)
    case 'exclude', ambStr = sprintf('%d ambiguous excluded', nAmb);
    case 'face',    ambStr = sprintf('%d ambiguous counted as FACE', nAmb);
    case 'nonface', ambStr = sprintf('%d ambiguous counted as NON-FACE', nAmb);
end
fprintf('Fixations selected: %d on-face, %d non-face (%s)\n', ...
    numel(faceIdx), numel(nonIdx), ambStr);
if ~strcmpi(ambiguousMode,'exclude') && nAmb > 0.3*sum(keepF)
    warning(['%.0f%% of kept fixations are ambiguous and were forced to ' ...
             '"%s". The contrast is diluted; confirm any effect with ' ...
             'ambiguousMode = ''exclude''.'], ...
        100*nAmb/sum(keepF), lower(ambiguousMode));
end
% Note: epochs that run off the array or touch a NaN are dropped inside
% epochHGA, per channel, and reported in bInfo.

if ~exist(outDir,'dir'), mkdir(outDir); end
results = struct('channel',{},'tt',{},'faceMean',{},'faceSem',{}, ...
    'nonMean',{},'nonSem',{},'diff',{},'clusters',{},'nFace',{},'nNon',{}, ...
    'hgaInfo',{},'baseInfo',{},'srcContacts',{},'anatGroup',{},'anatStr',{});

%% Per-channel HGA + contrast ----------------------------------------------
for kc = 1:numel(channels)
    ci = keepIdx(kc);
    sig = data(ci, :);

    % anatomy behind this channel (both members, for bipolar)
    src = srcLab{kc};
    ar  = anatT(ismember(anatT.label, src), :);
    if isempty(ar)
        anatGroup = ''; anatStr = '';
    else
        anatGroup = strjoin(unique(ar.group)', '/');
        anatStr   = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    % computeHGA interpolates non-finite samples before filtering and NaNs
    % them again afterwards, so a few dropout samples no longer kill the
    % whole channel. Only bail if there is nothing usable at all.
    if all(~isfinite(sig))
        warning('Channel "%s" is entirely NaN/Inf - skipping', channels{kc});
        continue
    end

    [hga, hgaInfo] = computeHGA(sig, fs, ...
        'freqs', hgaFreqs, 'filterDur', filterDur, 'bandNorm', bandNorm);

    if hgaInfo.pctBad > 5
        warning('Channel "%s": %.1f%% of samples were non-finite and interpolated.', ...
            channels{kc}, hgaInfo.pctBad);
    end

    [faceEp, nonEp, bInfo] = epochHGA(hga, faceIdx, nonIdx, win, baseMask, baselineMode);

    if size(faceEp,1) < minTrials || size(nonEp,1) < minTrials
        warning('Channel "%s": too few clean epochs (face=%d, non=%d) - skipping', ...
            channels{kc}, size(faceEp,1), size(nonEp,1));
        continue
    end

    faceMean = mean(faceEp,1); faceSem = std(faceEp,0,1)/sqrt(size(faceEp,1));
    nonMean  = mean(nonEp,1);  nonSem  = std(nonEp,0,1)/sqrt(size(nonEp,1));
    dff      = faceMean - nonMean;

    cl = clusterPermTest(faceEp, nonEp, nPerm, clusterAlpha);
    nSig = sum([cl.p] < 0.05);
    fprintf('%-10s [%-4s] face n=%d, non n=%d (dropped %d/%d) - %d sig cluster(s)\n', ...
        channels{kc}, anatGroup, bInfo.nA, bInfo.nB, ...
        bInfo.nDroppedA, bInfo.nDroppedB, nSig);

    results(end+1) = struct('channel',channels{kc},'tt',tt,'faceMean',faceMean, ...
        'faceSem',faceSem,'nonMean',nonMean,'nonSem',nonSem,'diff',dff, ...
        'clusters',cl,'nFace',size(faceEp,1),'nNon',size(nonEp,1), ...
        'hgaInfo',hgaInfo,'baseInfo',bInfo,'srcContacts',{src}, ...
        'anatGroup',anatGroup,'anatStr',anatStr); %#ok<SAGROW>

    fh = plotHGAContrast(channels{kc}, subID, block, movieNum, referencing, ...
        tt, faceMean, faceSem, nonMean, nonSem, dff, cl, outDir, ...
        anatStr, ambiguousMode);
    if closeFigures, close(fh); end
end

assert(~isempty(results), 'No channel produced a usable contrast.');

%% Line-noise sanity check across channels ---------------------------------
% If one sub-band sits well above its neighbours on a contact, the notch did
% not fully clean that electrode. Band 6 (120-130 Hz) is the usual offender.
bm = cat(1, results.hgaInfo);
bm = cat(1, bm.bandMean);                          % channels x nBands
bandRatio = bm ./ median(bm, 1);                   % vs across-channel median
[worst, wIdx] = max(bandRatio(:));
if worst > 3
    [wc, wb] = ind2sub(size(bandRatio), wIdx);
    warning(['Band %d (%d-%d Hz) on channel %s is %.1fx the across-channel ' ...
             'median. Check the notch on that contact.'], ...
        wb, hgaFreqs(wb), hgaFreqs(wb+1), results(wc).channel, worst);
end

%% Save ---------------------------------------------------------------------
outMat = fullfile(outDir, sprintf('%s_b%d_m%d_hga_face_amb-%s.mat', ...
    subID, block, movieNum, lower(ambiguousMode)));
save(outMat, 'results','channels','srcLab','anatT','referencing', ...
    'anatTargets','anatPctThr','anatRequireTop','anatHemi', ...
    'ambiguousMode','requireInMovie', ...
    'epochWin','baseWin','hgaFreqs','filterDur','bandNorm','baselineMode', ...
    'nPerm','clusterAlpha');
fprintf('Saved -> %s\n', outMat);

%% ======================= local functions ================================
function cl = clusterPermTest(A, B, nPerm, alpha)
% Cluster-based permutation test on the A-vs-B difference across time.
% Two-sample t per timepoint -> threshold -> contiguous clusters by summed t;
% null = max |cluster mass| under random condition relabeling.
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

function fh = plotHGAContrast(ch, subID, block, movieNum, ref, tt, fM, fS, nM, nS, dff, cl, outDir, anatStr, ambMode)
% Units are SD of the pooled baseline, on the log-envelope scale set by
% bandNorm = 'logz'.
unitStr = 'z (SD of pooled baseline)';
fh = figure('Color','w','Position',[110 110 950 760], 'Name', sprintf('%s %s HGA face', subID, ch));

ax1 = subplot(2,1,1); hold on;
shaded(tt, fM, fS, [0.80 0.20 0.20]); shaded(tt, nM, nS, [0.20 0.40 0.75]);
hf = plot(tt, fM, 'Color',[0.80 0.20 0.20], 'LineWidth',1.6);
hn = plot(tt, nM, 'Color',[0.20 0.40 0.75], 'LineWidth',1.6);
xline(0,'k--'); grid on; ylabel(['HGA (' unitStr ')']);
legend([hf hn], {'on-face','non-face'}, 'Location','best');
title({sprintf('%s b%d m%d - %s (%s) - HGA 70-150 Hz at fixation onset', ...
        subID, block, movieNum, ch, ref), anatStr}, 'Interpreter','none');

ax2 = subplot(2,1,2); hold on;
plot(tt, dff, 'k', 'LineWidth',1.6); xline(0,'k--'); yline(0,'-','Color',[.7 .7 .7]);
yl = ylim;
for i = 1:numel(cl)                 % shade significant clusters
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
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_hga_face.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function shaded(t, m, e, c)
t=t(:)'; m=m(:)'; e=e(:)';
fill([t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha',0.15, 'EdgeColor','none', 'HandleVisibility','off');
end
