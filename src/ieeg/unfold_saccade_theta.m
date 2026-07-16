function unfold_saccade_theta(subID, block, moviesToPool)
%UNFOLD_SACCADE_THETA  Deconvolved saccade-locked theta over a long window.
%
%   unfold_saccade_theta('NY961', 2, [1 2 3 4 5])
%
%   Uses the Unfold toolbox to model the continuous iEEG as a linear sum of
%   overlapping saccade responses, so ALL saccades are kept (no ISI gate) and
%   the analysis window can run past the mean ISI. Window here is asymmetric,
%   [-0.5 1.0] s, which is impossible to reach by exclusion (nearly every epoch
%   at +1 s contains a following saccade).
%
%   TWO outputs per target contact:
%     (1) Deconvolved EVOKED response (rERP): the overlap-corrected saccade-
%         locked time-domain average. This is exactly what the GLM estimates.
%     (2) Overlap-corrected TFR (power + ITPC): computed by removing each
%         event's MODELLED (evoked) overlap from the continuous signal, then
%         re-epoching and running the same Morlet TFR as the main pipeline.
%         IMPORTANT: this corrects the EVOKED overlap only. Induced power and
%         ITPC are not in the linear model, so residual induced overlap can
%         remain. Label figures "evoked-overlap-corrected", not "overlap-free".
%
%   Pooling is per-movie, same as compare_reref_theta_pooled.m: each movie is
%   its own continuous segment, fit separately, then pooled at the epoch/sum
%   level. No raw concatenation across movies.
%
%   Model: intercept-only, y ~ 1 (one saccade response). Face/non-face predictor
%   is added later by extending cfgDesign.formula and the event struct.
%
%   Requires: Unfold (uf_* on path) and EEGLAB (eeg_emptyset, eeg_checkset), plus
%   this repo's front-end helpers (ieeg_common, ieeg_reref, loadMovieWindow,
%   tobiiToEDF) which must be on the path.

if nargin < 1, subID = 'NY961'; end
if nargin < 2, block = 2; end
if nargin < 3, moviesToPool = [1 2 3 4 5]; end

%% ---- config (mirror compare_reref_theta_pooled.m) -----------------------
taskDir  = sprintf(['\\\\research-cifs.nyumc.org\\Research\\liua05lab\\liua05labspace\\' ...
    'R01_Naturalistic_learning\\%s\\tasks\\%s_FilmFest_Block%d-ECoG'], subID, subID, block);
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
fixDir   = 'D:\Data\eyetracking_data\sac_fix';
outDir   = 'D:\Data\eyetracking_data\pooled_compare';
if ~exist(outDir,'dir'), mkdir(outDir); end

applyNotch  = true;
shanks      = {'A','B','D','E','AT'};       % expandShanks strips primes
wmRef       = {'A','A9'; 'A''','A''7'; 'B','B8'; 'B''','B''8'; ...
               'D','D8'; 'E','E7'; 'E''','E''7'; 'AT','AT8'};   %#ok<NASGU> (WMREF not used here)
tfrChannels = {'B3','B2','B''2','D3','D2','E''2'};

ufWin       = [-0.5 1.0];        % asymmetric analysis window (s)
thetaBand   = [4 8];
freqRange   = [2 30];
nFreq       = 40;
tfrCycles   = 5;                 % match the .mat map in the main pipeline
baselineWin = [-0.4 -0.1];       % for TFR z-scoring, inside the pre-saccade span
methods     = {'CMR','BIP'};

freqs     = logspace(log10(freqRange(1)), log10(freqRange(2)), nFreq);
thetaMask = freqs>=thetaBand(1) & freqs<=thetaBand(2);
poolTag   = 'b2_pooled';

%% ---- PASS 1: per movie, fit GLM, accumulate rERP + corrected TFR --------
% Accumulators are running sums over movies (rERP) and over trials (TFR),
% memory-safe, same spirit as the main pipeline.
POOL = struct();
nSacTotal = 0; nMovies = 0;
tt = [];  % epoch time vector, set on first movie

for mv = moviesToPool
    L = fitOneMovieUnfold(subID, block, mv, taskDir, timesDir, fixDir, ...
        methods, ufWin, freqs, thetaMask, tfrCycles, baselineWin, tfrChannels, applyNotch);
    if isempty(L), continue; end
    nMovies = nMovies + 1;
    if isempty(tt), tt = L.tt; chanList = L.chanList; rerpT = L.rerpT; end

    for m = 1:numel(methods)
        nm = methods{m};
        if ~isfield(POOL, nm)
            POOL.(nm).rerpSum = repmat({zeros(1,numel(rerpT))}, 1, numel(chanList));
            POOL.(nm).rerpN   = zeros(1, numel(chanList));
            POOL.(nm).powSum  = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
            POOL.(nm).phSum   = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
            POOL.(nm).tfrN    = zeros(1, numel(tfrChannels));
        end
        % rERP (deconvolved evoked), one beta per channel -> pool by movie mean
        for kc = 1:numel(chanList)
            if L.(nm).rerpN(kc) > 0
                POOL.(nm).rerpSum{kc} = POOL.(nm).rerpSum{kc} + L.(nm).rerp{kc};
                POOL.(nm).rerpN(kc)   = POOL.(nm).rerpN(kc) + 1;
            end
        end
        % overlap-corrected TFR sums, per target
        for t = 1:numel(tfrChannels)
            POOL.(nm).powSum{t} = POOL.(nm).powSum{t} + L.(nm).powSum{t};
            POOL.(nm).phSum{t}  = POOL.(nm).phSum{t}  + L.(nm).phSum{t};
            POOL.(nm).tfrN(t)   = POOL.(nm).tfrN(t)   + L.(nm).tfrN(t);
        end
    end
    nSacTotal = nSacTotal + L.nSac;
    fprintf('  movie %d: %d saccades (pool now %d)\n', mv, L.nSac, nSacTotal);
end
fprintf('PASS 1 done. Pooled saccades: %d across %d movies\n', nSacTotal, nMovies);

%% ---- finalize: mean rERP, ITPC + mean power -----------------------------
R = struct();
for m = 1:numel(methods)
    nm = methods{m};
    R.(nm).rerp = cell(1,numel(chanList));
    for kc = 1:numel(chanList)
        n = max(POOL.(nm).rerpN(kc),1);
        R.(nm).rerp{kc} = POOL.(nm).rerpSum{kc} / n;
    end
    R.(nm).pow  = cell(1,numel(tfrChannels));
    R.(nm).itpc = cell(1,numel(tfrChannels));
    for t = 1:numel(tfrChannels)
        N = max(POOL.(nm).tfrN(t),1);
        R.(nm).pow{t}  = POOL.(nm).powSum{t} / N;              % mean z-power, nFreq x nTime
        R.(nm).itpc{t} = abs(POOL.(nm).phSum{t}) / N;          % ITPC, nFreq x nTime
    end
end

%% ---- figures: rERP (long window) + corrected TFR per target -------------
plotResults(R, methods, chanList, tfrChannels, rerpT, tt, freqs, thetaBand, ...
    subID, poolTag, nSacTotal, outDir);

%% ---- save ---------------------------------------------------------------
Tfr = struct('freqs',freqs,'t',tt,'channels',{tfrChannels}, ...
    'numCycles',tfrCycles,'thetaBand',thetaBand);
for m = 1:numel(methods)
    nm = methods{m};
    Tfr.(nm).pow  = R.(nm).pow;
    Tfr.(nm).itpc = R.(nm).itpc;
end
Rerp = struct('t', rerpT, 'channels', {chanList});
for m = 1:numel(methods), Rerp.(methods{m}) = R.(methods{m}).rerp; end
save(fullfile(outDir, sprintf('%s_%s_unfold_compare.mat', subID, poolTag)), ...
    'R','Tfr','Rerp','chanList','tt','thetaBand','tfrChannels','nSacTotal','ufWin','-v7.3');
fprintf('Saved %s_%s_unfold_compare.mat\n', subID, poolTag);
end

%% ========================================================================
function L = fitOneMovieUnfold(subID, block, movieNum, taskDir, timesDir, fixDir, ...
    methods, ufWin, freqs, thetaMask, tfrCycles, baselineWin, tfrChannels, applyNotch)
L = [];
[startSec, endSec] = loadMovieWindow(timesDir, subID, block, movieNum);
edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block%d.EDF', subID, block));
if exist(edfPath,'file')~=2
    hits = dir(fullfile(taskDir,'**','*.EDF')); if isempty(hits), return; end
    edfPath = fullfile(hits(1).folder, hits(1).name);
end
D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
fs = D.fs;

% saccades -> sample indices into D.data (NO ISI gate: keep all)
fixStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
fpath = fullfile(fixDir, [fixStem '_fix.mat']);
if exist(fpath,'file')~=2, warning('no _fix.mat for movie %d', movieNum); return; end
Sfx = load(fpath);
[sacTable, tobiiOnsetUs] = getSaccades(Sfx);
edfSec  = tobiiToEDF(sacTable.start_tobii_us, startSec, tobiiOnsetUs, fs);
sacSamp = round((edfSec - D.t(1))*fs) + 1;
sacSamp = sacSamp(sacSamp>=1 & sacSamp<=size(D.data,2));
sacSamp = sort(sacSamp(:));
if numel(sacSamp) < 5, warning('movie %d: only %d saccades, skipping', movieNum, numel(sacSamp)); return; end

% references (deterministic, per movie) -- full montage
[datCMR, labCMR] = ieeg_reref(D.data, D.labels, 'median');
[datBIP, labBIP] = ieeg_reref(D.data, D.labels, 'bipolar');

win  = round(ufWin(1)*fs):round(ufWin(2)*fs);
tt   = win/fs;
baseMask = tt>=baselineWin(1) & tt<=baselineWin(2);
chanList = labCMR(:)';                    % full montage channel list (CMR labels)

L = struct(); L.fs=fs; L.tt=tt; L.chanList=chanList; L.nSac=numel(sacSamp);
L.movieNum = movieNum; L.rerpT = [];   % set below from uf_condense

MM = {'CMR', datCMR, labCMR; 'BIP', datBIP, labBIP};
for m = 1:size(MM,1)
    nm = MM{m,1}; dat = MM{m,2}; lab = MM{m,3};

    % ---- build EEG struct (full montage) ----
    EEG = eeg_emptyset();
    EEG.data   = dat;                     % channels x time
    EEG.srate  = fs;
    EEG.nbchan = size(dat,1);
    EEG.pnts   = size(dat,2);
    EEG.trials = 1;
    EEG.xmin   = 0;
    EEG.xmax   = (EEG.pnts-1)/fs;
    EEG.times  = (0:EEG.pnts-1)/fs*1000;
    EEG.chanlocs = struct('labels', lab(:)');

    % events: one 'saccade' per sacSamp (latency in samples, 1-based)
    latc = num2cell(sacSamp);
    [EEG.event(1:numel(latc)).latency] = latc{:};
    [EEG.event(1:numel(latc)).type]    = deal('saccade');
    EEG = eeg_checkset(EEG, 'eventconsistency');

    % ---- Unfold: design -> time-expand -> fit ----
    cfgDesign = struct('eventtypes', {{'saccade'}}, 'formula', 'y ~ 1');
    EEG = uf_designmat(EEG, cfgDesign);
    EEG = uf_timeexpandDesignmat(EEG, struct('timelimits', ufWin));
    EEG = uf_glmfit(EEG);
    ufr = uf_condense(EEG);               % ufr.beta: chan x time x predictor
    if isempty(L.rerpT), L.rerpT = ufr.times(:)'; end

    % rERP (deconvolved evoked) per channel = intercept beta
    L.(nm).rerp  = cell(1,numel(chanList));
    L.(nm).rerpN = zeros(1,numel(chanList));
    for kc = 1:numel(chanList)
        ci = find(strcmp(lab, chanList{kc}), 1);   % CMR labels are the chanList
        if isempty(ci)
            % bipolar labels differ (e.g. B3-B4); map by the anchor contact
            ci = find(startsWith(lab, [chanList{kc} '-']), 1);
        end
        if isempty(ci), L.(nm).rerp{kc}=zeros(1,numel(ufr.times)); continue; end
        L.(nm).rerp{kc}  = squeeze(ufr.beta(ci,:,1))';   % 1 x time
        L.(nm).rerpN(kc) = 1;
    end

    % ---- overlap-corrected continuous signal for TFR ----
    % Reconstruct the modelled continuous signal from the fit, then form the
    % residual + this-event kernel so each epoch has OTHER events' evoked
    % overlap removed. uf_predictContinuous returns the modelled signal; the
    % corrected signal = raw - modelled_all + modelled_thisEventKernelOnly.
    % Practically: corrected = raw - (sum of all other events' modelled evoked).
    corr = overlapCorrectedContinuous(EEG, dat, sacSamp, fs, ufWin);

    % ---- TFR on corrected epochs (targets only), memory-safe sums ----
    L.(nm).powSum = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
    L.(nm).phSum  = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
    L.(nm).tfrN   = zeros(1, numel(tfrChannels));
    for t = 1:numel(tfrChannels)
        ch = tfrChannels{t};
        ci = find(strcmp(lab, ch), 1);
        if isempty(ci), ci = find(startsWith(lab, [ch '-']), 1); end
        if isempty(ci), continue; end
        [ps, phs, nn] = tfrEpochs(corr(ci,:), fs, sacSamp, win, freqs, tfrCycles, baseMask);
        L.(nm).powSum{t} = ps;
        L.(nm).phSum{t}  = phs;
        L.(nm).tfrN(t)   = nn;
    end
end
end

%% ========================================================================
function corr = overlapCorrectedContinuous(EEG, raw, sacSamp, fs, ufWin)
% Remove neighbouring events' MODELLED evoked overlap from the continuous
% signal. Uses Unfold's own modelled prediction: predicted continuous = the
% design matrix times the betas. Subtract the full prediction, then add back
% each epoch's own kernel at epoch time. Since every event is the same
% intercept kernel here, "subtract all, add self" == "subtract all others".
%
% Implementation: build the modelled continuous signal via uf_predictContinuous
% if available; else reconstruct from EEG.unfold (Xdc * beta). Then for the TFR
% we want, at each event, the signal with only THAT event's kernel present:
%     corrected = raw - (modelledAll - selfKernel)
% We compute modelledAll once; selfKernel is added back inside tfrEpochs would
% double-book, so we bake "add self" into corr by adding the per-event kernel
% back at its latency. For intercept-only, selfKernel is identical for every
% event, so we add the condensed beta at each latency.
nCh = size(raw,1); nT = size(raw,2);

% modelled continuous (all events): try uf_predictContinuous, else Xdc*beta
modelledAll = [];
try
    P = uf_predictContinuous(EEG);          %#ok<NASGU>  % some Unfold builds
    if isfield(P,'data'), modelledAll = P.data; end
catch
    modelledAll = [];
end
if isempty(modelledAll)
    % reconstruct from the time-expanded design matrix and betas
    % EEG.unfold.Xdc : (time x (nPred*nTimeexpand)),  EEG.unfold.beta_dc : chan x that
    Xdc  = EEG.unfold.Xdc;                   % sparse time x P
    bdc  = EEG.unfold.beta_dc;               % chan x P  (deconv betas, time-expanded)
    modelledAll = (Xdc * bdc.').';           % chan x time
end

% self kernel (condensed evoked beta) per channel, at epoch samples
ufr = uf_condense(EEG);                      % chan x time x 1
kern = squeeze(ufr.beta(:,:,1));             % chan x epochTime
kOff = round(ufWin(1)*fs);                   % first epoch sample offset (negative)

selfAdd = zeros(nCh, nT);
kLen = size(kern,2);
for j = 1:numel(sacSamp)
    a = sacSamp(j) + kOff;                   % epoch start sample in continuous
    idx = a:(a+kLen-1);
    ok  = idx>=1 & idx<=nT;
    selfAdd(:, idx(ok)) = selfAdd(:, idx(ok)) + kern(:, ok);
end

corr = raw - modelledAll + selfAdd;          % remove others' evoked overlap
end

%% ========================================================================
function [powSum, phSum, nTr] = tfrEpochs(sig, fs, sacSamp, win, tfrFreqs, nCyc, baseMask)
% Memory-safe Morlet TFR: SUM over trials of z-scored power (nFreq x nTime)
% and SUM of unit phasors (nFreq x nTime, complex), plus trial count. Matches
% the per-trial per-freq baseline z-scoring used in the main pipeline.
nF = numel(tfrFreqs); nTt = numel(win);
powSum = zeros(nF, nTt); phSum = complex(zeros(nF, nTt)); nTr = 0;
valid = sacSamp(sacSamp+win(1)>=1 & sacSamp+win(end)<=numel(sig));
for kf = 1:nF
    f0 = tfrFreqs(kf);
    wl = morletWavelet(f0, nCyc, fs);
    conv1 = conv(sig, wl, 'same');           % analytic-ish, complex
    ep = zeros(numel(valid), nTt);
     ph = complex(zeros(numel(valid), nTt));
    for j = 1:numel(valid)
        seg = conv1(valid(j)+win);
        ep(j,:) = abs(seg).^2;
        ph(j,:) = seg ./ abs(seg);
    end
    b  = mean(ep(:, baseMask), 2);
    sd = std(ep(:, baseMask), 0, 2); sd(sd==0)=1;
    z  = (ep - b) ./ sd;                     % per-trial z vs its own baseline
    powSum(kf,:) = sum(z, 1);
    phSum(kf,:)  = sum(ph, 1);
end
nTr = numel(valid);
end

function wl = morletWavelet(f0, nCyc, fs)
sigT = nCyc/(2*pi*f0);
t = -3*sigT:1/fs:3*sigT;
wl = exp(2i*pi*f0*t) .* exp(-t.^2/(2*sigT^2));
wl = wl / sum(abs(wl));
end

%% ========================================================================
function plotResults(R, methods, chanList, tfrChannels, rerpT, tt, freqs, thetaBand, subID, poolTag, nSac, outDir)
% (a) rERP long-window overlay per target (CMR vs BIP)
cols = struct('CMR',[0 0.45 0.74], 'BIP',[0.85 0.33 0.10]);
for t = 1:numel(tfrChannels)
    ch = tfrChannels{t};
    kc = find(strcmp(chanList, ch),1);
    if isempty(kc), continue; end
    fh = figure('Color','w','Position',[100 100 700 300]); ax = axes(fh); hold(ax,'on');
    for m = 1:numel(methods)
        nm = methods{m};
        plot(ax, rerpT, R.(nm).rerp{kc}, 'Color', cols.(nm), 'LineWidth', 1.3);
    end
    xline(ax,0,'k:'); xlabel(ax,'time from saccade onset (s)'); ylabel(ax,'deconvolved \muV');
    legend(ax, methods, 'Location','best'); box(ax,'on');
    title(ax, sprintf('%s %s - %s deconvolved rERP (N=%d)', subID, poolTag, ch, nSac), 'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_unfold_rerp_%s.png', subID, poolTag, safeName(ch))));
    close(fh);
end
% (b) corrected TFR power + ITPC per target
for t = 1:numel(tfrChannels)
    ch = tfrChannels{t};
    fh = figure('Color','w','Position',[100 100 1100 750]);
    tl = tiledlayout(fh,2,numel(methods),'Padding','compact','TileSpacing','compact');
    for m = 1:numel(methods)
        nm = methods{m};
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), R.(nm).pow{t});
        set(ax,'YDir','normal'); axis(ax,'tight'); title(ax, sprintf('%s - %s power', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:'); colorbar(ax);
    end
    for m = 1:numel(methods)
        nm = methods{m};
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), R.(nm).itpc{t});
        set(ax,'YDir','normal'); axis(ax,'tight'); title(ax, sprintf('%s - %s ITPC', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:'); colorbar(ax);
    end
    title(tl, sprintf('%s %s - %s  (evoked-overlap-corrected, N=%d)', subID, poolTag, ch, nSac), 'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_unfold_tfr_%s.png', subID, poolTag, safeName(ch))));
    close(fh);
end
end

function setFreqTicks(ax, freqs, thetaBand)
yl = interp1(freqs, 1:numel(freqs), [2 4 8 15 20], 'nearest','extrap');
set(ax,'YTick',yl,'YTickLabel',{'2','4','8','15','20'}); ylabel(ax,'frequency (Hz)');
for b = thetaBand
    yb = interp1(freqs, 1:numel(freqs), b, 'nearest','extrap');
    yline(ax, yb, '--', 'Color',[.4 .4 .4]);
end
xlabel(ax,'time from saccade onset (s)');
end

function s = safeName(ch), s = strrep(ch,'''','_'); end

%% ---- helpers copied from the main pipeline (keep identical) -------------
function [sacTable, tobiiOnsetUs] = getSaccades(Sfx)
if isfield(Sfx,'events')
    ev = Sfx.events; ty = string(ev.type);
    sacTable = ev(ty=="saccade", :);
    if ~ismember('start_tobii_us', sacTable.Properties.VariableNames)
        error('events has no start_tobii_us'); end
else
    error('no events table in _fix.mat');
end
if isfield(Sfx,'tobii_ts'), tobiiOnsetUs = Sfx.tobii_ts(1);
else, tobiiOnsetUs = min(sacTable.start_tobii_us); end
end

function exportFig(fh,png)
try, exportgraphics(fh,png,'Resolution',150); catch, print(fh,png,'-dpng'); end
end
