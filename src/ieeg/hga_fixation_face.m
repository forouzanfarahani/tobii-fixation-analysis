%% High-gamma activity (HGA) locked to FIXATION onset: face vs non-face
%
%  For channels on shanks A-F (primes auto-included), computes broadband
%  high-gamma power (70-150 Hz, multi-band) locked to fixation onset, split by
%  whether the fixation landed on a face. Produces, per channel:
%    - HGA time course for face and non-face fixations (mean +/- SEM)
%    - the face - nonface CONTRAST with cluster-based permutation significance
%
%  The contrast is the point: both conditions share the same fixation/saccade
%  statistics, so the difference cancels oculomotor/rhythmic confounds that a
%  single-condition average cannot. This mirrors the correct-vs-incorrect
%  design in the reference (Henin/London) hippocampal saccade analysis.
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
%  ambiguous, in_movie, start_tobii_us, onset_s. Ambiguous fixations excluded.
%
%  Requires: BioSig (sload), Signal Processing TB.
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  epochHGA (expandShanks is local here). Add ieeg/ to the path.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
subID       = 'NY962';
block       = 2;
movieNum    = 2;
shanks      = {'A','B','C','D','E','F'};   % base letters; primes auto-included
referencing = 'laplacian';           % 'monopolar' | 'median' (CMR) | 'bipolar' | 'laplacian'
applyNotch  = true;
closeFigures= true;

% --- epoching -------------------------------------------------------------
epochWin    = [-0.3 0.6];         % s around fixation onset (must cover baseWin)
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
excludeAmbiguous = true;          % drop borderline on/off-face fixations
requireInMovie   = true;          % keep only fixations inside the movie frame

% --- stats ----------------------------------------------------------------
nPerm       = 1000;               % permutations for the cluster test
clusterAlpha= 0.05;               % cluster-forming threshold (per-timepoint)
minTrials   = 10;                 % minimum clean epochs per condition

eyeSubID    = subID;              % _face.csv id (usually same as subID)
faceStem    = sprintf('%s_movie_block_%d_movie_%d', eyeSubID, block, movieNum);

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
taskDir  = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
faceDir  = 'D:\Data\eyetracking_data\face_fix';
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_face';

%% Movie window + EDF -------------------------------------------------------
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

channels = expandShanks(labels, shanks);
fprintf('Shanks %s -> %d recorded contacts.\n', strjoin(shanks,','), numel(channels));
assert(~isempty(channels), 'No channels to analyze.');

%% Fixations (face labels) --------------------------------------------------
facePath = fullfile(faceDir, [faceStem '_face.csv']);
assert(exist(facePath,'file')==2, 'face file not found: %s', facePath);
F = readtable(facePath);
onFace = logical(F.on_face);
amb    = logical(F.ambiguous);
keepF  = true(height(F),1);
if excludeAmbiguous, keepF = keepF & ~amb; end
if requireInMovie && ismember('in_movie', F.Properties.VariableNames)
    keepF = keepF & logical(F.in_movie);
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
fprintf('Fixations selected: %d on-face, %d non-face (ambiguous %s)\n', ...
    numel(faceIdx), numel(nonIdx), ternary(excludeAmbiguous,'excluded','kept'));
% Note: epochs that run off the array or touch a NaN are dropped inside
% epochHGA, per channel, and reported in bInfo.

if ~exist(outDir,'dir'), mkdir(outDir); end
results = struct('channel',{},'tt',{},'faceMean',{},'faceSem',{}, ...
    'nonMean',{},'nonSem',{},'diff',{},'clusters',{},'nFace',{},'nNon',{}, ...
    'hgaInfo',{},'baseInfo',{});

%% Per-channel HGA + contrast ----------------------------------------------
for kc = 1:numel(channels)
    ci = find(strcmp(labels, channels{kc}), 1);
    if isempty(ci)
        warning('Channel "%s" not found - skipping', channels{kc});
        continue
    end
    sig = data(ci, :);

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
    fprintf('Channel %-8s: face n=%d, non n=%d (dropped %d/%d) - %d significant cluster(s)\n', ...
        channels{kc}, bInfo.nA, bInfo.nB, bInfo.nDroppedA, bInfo.nDroppedB, nSig);

    results(end+1) = struct('channel',channels{kc},'tt',tt,'faceMean',faceMean, ...
        'faceSem',faceSem,'nonMean',nonMean,'nonSem',nonSem,'diff',dff, ...
        'clusters',cl,'nFace',size(faceEp,1),'nNon',size(nonEp,1), ...
        'hgaInfo',hgaInfo,'baseInfo',bInfo); %#ok<SAGROW>

    fh = plotHGAContrast(channels{kc}, subID, block, movieNum, referencing, ...
        tt, faceMean, faceSem, nonMean, nonSem, dff, cl, outDir);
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
outMat = fullfile(outDir, sprintf('%s_b%d_m%d_hga_face.mat', subID, block, movieNum));
save(outMat, 'results','channels','referencing','epochWin','baseWin', ...
    'hgaFreqs','filterDur','bandNorm','baselineMode','nPerm','clusterAlpha');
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

function chans = expandShanks(labels, shanks)
want = upper(string(shanks(:)')); sh = strings(numel(labels),1); num = nan(numel(labels),1);
for i = 1:numel(labels)
    tok = regexp(labels{i}, '^([A-Za-z]+''?)(\d+)', 'tokens', 'once');
    if ~isempty(tok), sh(i) = tok{1}; num(i) = str2double(tok{2}); end
end
base = erase(sh, "'"); keep = ismember(upper(base), want) & sh ~= "";
idx = find(keep);
T = table(sh(idx), num(idx), labels(idx), 'VariableNames', {'sh','n','lab'});
T = sortrows(T, {'sh','n'}); chans = reshape(cellstr(T.lab), 1, []);
end

function out = ternary(c,a,b), if c, out=a; else, out=b; end, end

function fh = plotHGAContrast(ch, subID, block, movieNum, ref, tt, fM, fS, nM, nS, dff, cl, outDir)
% Units are SD of the pooled baseline, on the log-envelope scale set by
% bandNorm = 'logz'.
unitStr = 'z (SD of pooled baseline)';
fh = figure('Color','w','Position',[110 110 950 720], 'Name', sprintf('%s %s HGA face', subID, ch));

ax1 = subplot(2,1,1); hold on;
shaded(tt, fM, fS, [0.80 0.20 0.20]); shaded(tt, nM, nS, [0.20 0.40 0.75]);
hf = plot(tt, fM, 'Color',[0.80 0.20 0.20], 'LineWidth',1.6);
hn = plot(tt, nM, 'Color',[0.20 0.40 0.75], 'LineWidth',1.6);
xline(0,'k--'); grid on; ylabel(['HGA (' unitStr ')']);
legend([hf hn], {'on-face','non-face'}, 'Location','best');
title(sprintf('%s b%d m%d - %s (%s) - HGA 70-150 Hz at fixation onset', ...
    subID, block, movieNum, ch, ref), 'Interpreter','none');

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
title('Contrast: on-face minus non-face (shaded = significant cluster, uncorrected for overlap)');
linkaxes([ax1 ax2],'x'); xlim([tt(1) tt(end)]);
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_hga_face.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function shaded(t, m, e, c)
t=t(:)'; m=m(:)'; e=e(:)';
fill([t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha',0.15, 'EdgeColor','none', 'HandleVisibility','off');
end
