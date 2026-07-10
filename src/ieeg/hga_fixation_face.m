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
%  Face labels come from categorizeFixationsFace (_face.csv): on_face,
%  ambiguous, in_movie, start_tobii_us, onset_s. Ambiguous fixations excluded.
%
%  Requires: BioSig (sload), Signal Processing TB.
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, (expandShanks
%  is local here). Add ieeg/ to the path.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
subID       = 'NY703_2';
block       = 1;
movieNum    = 1;
shanks      = {'A','B','C','D','E','F'};   % base letters; primes auto-included
referencing = 'median';           % 'monopolar' | 'median' (CMR) | 'bipolar' | 'laplacian'
applyNotch  = true;
closeFigures= true;

epochWin    = [-0.2 0.6];         % s around fixation onset
baseWin     = [-0.2 -0.05];       % s, baseline for HGA normalization
hgaFreqs    = 70:10:150;          % HGA sub-band edges (10-Hz bands, matches lab my_hga)
firOrder    = 300;                % FIR order for sub-band filters (lab my_hga default)
bandNorm    = 'zscore';           % per-band 1/f correction: z-score each band before averaging
                                  % ('mean'|'zscore'|'dB'; zscore accounts for 1/f, recommended)
powerNorm   = 'zscore';           % epoch baseline norm: 'zscore' (SDs from baseline) | 'db'
excludeAmbiguous = true;          % drop borderline on/off-face fixations
requireInMovie   = true;          % keep only fixations inside the movie frame
nPerm       = 1000;               % permutations for the cluster test
clusterAlpha= 0.05;               % cluster-forming threshold (per-timepoint)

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
edgeOK = (locIdx + win(1) >= 1) & (locIdx + win(end) <= size(data,2));

faceIdx = locIdx(keepF & onFace  & edgeOK);
nonIdx  = locIdx(keepF & ~onFace & edgeOK);
fprintf('Fixations: %d on-face, %d non-face (ambiguous %s, edge-dropped %d)\n', ...
    numel(faceIdx), numel(nonIdx), ...
    ternary(excludeAmbiguous,'excluded','kept'), sum(~edgeOK));
assert(numel(faceIdx) >= 10 && numel(nonIdx) >= 10, ...
    'Too few fixations in one condition (face=%d, non=%d).', numel(faceIdx), numel(nonIdx));

if ~exist(outDir,'dir'), mkdir(outDir); end
results = struct('channel',{},'tt',{},'faceMean',{},'faceSem',{}, ...
    'nonMean',{},'nonSem',{},'diff',{},'clusters',{},'nFace',{},'nNon',{});

%% Per-channel HGA + contrast ----------------------------------------------
for kc = 1:numel(channels)
    ci = find(strcmp(labels, channels{kc}), 1);
    if isempty(ci), warning('Channel "%s" not found — skipping', channels{kc}); continue; end
    sig = data(ci, :);
    if any(~isfinite(sig)), warning('Channel "%s" has NaN/Inf — skipping', channels{kc}); continue; end

    hga = computeHGA(sig, fs, hgaFreqs, firOrder, bandNorm);   % continuous HGA (lab my_hga recipe)

    faceEp = epochNorm(hga, faceIdx, win, baseMask, powerNorm);
    nonEp  = epochNorm(hga, nonIdx,  win, baseMask, powerNorm);

    faceMean = mean(faceEp,1); faceSem = std(faceEp,0,1)/sqrt(size(faceEp,1));
    nonMean  = mean(nonEp,1);  nonSem  = std(nonEp,0,1)/sqrt(size(nonEp,1));
    dff      = faceMean - nonMean;

    cl = clusterPermTest(faceEp, nonEp, nPerm, clusterAlpha);
    nSig = sum([cl.p] < 0.05);
    fprintf('Channel %-8s: face n=%d, non n=%d — %d significant cluster(s)\n', ...
        channels{kc}, size(faceEp,1), size(nonEp,1), nSig);

    results(end+1) = struct('channel',channels{kc},'tt',tt,'faceMean',faceMean, ...
        'faceSem',faceSem,'nonMean',nonMean,'nonSem',nonSem,'diff',dff, ...
        'clusters',cl,'nFace',size(faceEp,1),'nNon',size(nonEp,1)); %#ok<SAGROW>

    fh = plotHGAContrast(channels{kc}, subID, block, movieNum, referencing, ...
        tt, faceMean, faceSem, nonMean, nonSem, dff, cl, powerNorm, outDir);
    if closeFigures, close(fh); end
end

save(fullfile(outDir, sprintf('%s_b%d_m%d_hga_face.mat', subID, block, movieNum)), ...
    'results','channels','referencing','epochWin','baseWin','hgaFreqs','firOrder','bandNorm','powerNorm');
fprintf('Saved -> %s\n', fullfile(outDir, sprintf('%s_b%d_m%d_hga_face.mat', subID, block, movieNum)));

%% ======================= local functions ================================
function hga = computeHGA(sig, fs, freqs, firOrder, bandNorm)
% Broadband high-gamma matching the lab my_hga.m recipe: FIR sub-band filter,
% Hilbert envelope, normalize each band, average across bands. Uses the lab's
% my_hga.m directly if it is on the path; otherwise replicates it here.
if exist('my_hga','file') == 2
    hga = my_hga(sig, fs, 'freqs', freqs, 'fir_order', firOrder, 'norm_method', bandNorm)';
    return;
end
dat = sig(:);
nb  = numel(freqs) - 1;
filt = zeros(numel(dat), nb);
for fi = 1:nb
    b = fir1(firOrder, [freqs(fi)/(fs/2) freqs(fi+1)/(fs/2)]);
    filt(:,fi) = abs(hilbert(filtfilt(b, 1, dat)));       % band envelope (not squared)
end
switch lower(bandNorm)
    case 'mean',   nf = filt ./ mean(filt,1);
    case 'zscore', nf = (filt - mean(filt,1)) ./ std(filt,0,1);
    case 'db',     nf = 10*log10(filt);
    otherwise, error('bandNorm must be ''mean'', ''zscore'', or ''dB''');
end
hga = mean(nf, 2)';                                        % 1 x time
end

function ep = epochNorm(hga, idx, win, baseMask, powerNorm)
% Epoch the HGA around each onset and baseline-normalize per trial.
n = numel(idx); ep = zeros(n, numel(win));
for it = 1:n
    e = hga(idx(it) + win);
    if strcmpi(powerNorm,'zscore')
        ep(it,:) = (e - mean(e(baseMask))) / std(e(baseMask));
    else
        ep(it,:) = 10*log10(e ./ mean(e(baseMask)));   % note: hga can be <=0 after z; db less apt
    end
end
end

function cl = clusterPermTest(A, B, nPerm, alpha)
% Cluster-based permutation test on the A-vs-B difference across time.
% Two-sample t per timepoint -> threshold -> contiguous clusters by summed t;
% null = max |cluster mass| under random condition relabeling.
nA = size(A,1); nB = size(B,1); all = [A; B]; nT = size(A,2);
tThr = tinv(1 - alpha/2, nA + nB - 2);
tObs = twoSampleT(A, B);
obs  = findClusters(tObs, tThr);
if isempty(obs), cl = struct('range',{},'mass',{},'p',{}); return; end
nullMax = zeros(nPerm,1);
for pI = 1:nPerm
    idx = randperm(nA + nB);
    pa = all(idx(1:nA), :); pb = all(idx(nA+1:end), :);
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

function fh = plotHGAContrast(ch, subID, block, movieNum, ref, tt, fM, fS, nM, nS, dff, cl, powerNorm, outDir)
unitStr = ternary(strcmpi(powerNorm,'zscore'), 'z (SD from baseline)', 'dB');
fh = figure('Color','w','Position',[110 110 950 720], 'Name', sprintf('%s %s HGA face', subID, ch));

ax1 = subplot(2,1,1); hold on;
shaded(tt, fM, fS, [0.80 0.20 0.20]); shaded(tt, nM, nS, [0.20 0.40 0.75]);
hf = plot(tt, fM, 'Color',[0.80 0.20 0.20], 'LineWidth',1.6);
hn = plot(tt, nM, 'Color',[0.20 0.40 0.75], 'LineWidth',1.6);
xline(0,'k--'); grid on; ylabel(['HGA (' unitStr ')']);
legend([hf hn], {'on-face','non-face'}, 'Location','best');
title(sprintf('%s b%d m%d — %s (%s) — HGA 70–150 Hz at fixation onset', ...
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
title('Contrast: on-face − non-face (shaded = significant cluster)');
linkaxes([ax1 ax2],'x'); xlim([tt(1) tt(end)]);
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_hga_face.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function shaded(t, m, e, c)
t=t(:)'; m=m(:)'; e=e(:)';
fill([t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha',0.15, 'EdgeColor','none', 'HandleVisibility','off');
end
