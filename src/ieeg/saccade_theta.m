%% Theta power + phase reset (ITPC) locked to SACCADE ONSET, one movie
%
%  For each requested channel, epochs the iEEG around saccade onset and shows:
%    - time-frequency POWER (baseline-normalized, dB)
%    - inter-trial phase coherence (ITPC) = phase reset
%    - theta-band (4-8 Hz) power and ITPC time courses
%
%  Saccade onsets come from our ClusterFix pipeline (_fix.mat, absolute Tobii
%  time) and are mapped to EDF samples via the movie's trigger anchor:
%      edf_sec = movieStartSec + (sac_tobii_us - tobii_ts(1))/1e6
%  (single-anchor map; upgrade to a drift-corrected fit later if needed).
%
%  NOTE (overlap caveat): saccades recur every ~300 ms, so the pre-saccade
%  baseline is partly contaminated by the previous event. Fine for a first
%  look; deconvolution/GLM would remove it later.
%
%  Requires: BioSig (sload), Signal Processing TB.
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref (add ieeg/ to the path).
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
subID       = 'NY703_2';
block       = 1;
movieNum    = 1;
% Channels to analyze. Either list explicit contacts, or give shank letters in
% `shanks` and every recorded contact on them (primes auto-included) is expanded.
shanks      = {'A','B','C','D','E','F'};  % base letters; primed shanks auto-included if recorded
channels    = {};                 % explicit contacts; used only when shanks is empty
                                  % (primed shank in explicit form: {'B''3'} = B'3)
closeFigures= true;               % save PNGs and close (recommended for many channels)
referencing = 'monopolar';        % 'monopolar' | 'median' | 'bipolar' | 'laplacian' | 'wmref'
% For 'wmref': per-shank white-matter contact to subtract (removes the saccadic
% spike artifact / shared signal). Nx2 cell {shank, WM contact}; primed shanks
% in double-quotes. Only used when referencing='wmref'.
wmRef       = {'A','A3'; 'B','B2'; 'C','C2'};   % <-- set to your actual WM contacts
applyNotch  = true;

epochWin    = [-0.5 0.5];         % s around saccade onset
baseWin     = [-0.4 -0.1];        % s, baseline for power normalization
isiGate     = 0.3;                % s — min inter-saccade interval to keep (0 = off)
gateSide    = 'prev';             % 'prev' | 'next' | 'both' — which neighbour must be clear
freqRange   = [2 30];             % Hz
nFreq       = 40;                 % log-spaced frequencies
nCycles     = 7;                  % Morlet cycles. Scalar = fixed (matches lab
                                  % time_freq_wavelet.m). A [lo hi] pair = variable
                                  % across frequency (e.g. [3 8]).
thetaBand   = [4 8];              % Hz
powerNorm   = 'zscore';           % 'db' (10log10 ratio) | 'zscore' (SDs from baseline)
rawEpochNorm= 'uv';               % raw-epoch image: 'uv' (baseline-subtracted) | 'zscore' (per-trial)

% --- overlap / rhythm controls (both run on the same channels as the main run) ---
runSurrogate = true;    % circular-shift surrogate null for theta ITPC & power at t=0
nSurrogate   = 500;     % number of circular shifts (500-1000 typical)
runDeconv    = true;    % overlap-corrected response (unfold if installed, else built-in)
deconvWin    = [-0.2 0.6];  % s, response kernel support for deconvolution
runDeconvDiag= true;    % ISI-split diagnostic: does the deconvolved kernel match
                        % the long-ISI naive avg (clean) but differ from the short-
                        % ISI one (leaky)?  Best evidence that overlap was removed.
runRawEpochs = true;    % figure of raw (post-notch) single-trial epochs + average

% eye-tracking _fix.mat stem. Defaults to subID (fix files carry the same id,
% e.g. NY703_2). Override eyeSubID only if a subject's fix files differ.
eyeSubID    = subID;
fixStem     = sprintf('%s_movie_block_%d_movie_%d', eyeSubID, block, movieNum);

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
taskDir  = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
fixDir   = 'D:\Data\eyetracking_data\sac_fix';
outDir   = 'D:\Data\eyetracking_data\ieeg_saccade_theta';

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

% pad the window so epochs near movie edges have data (+ wavelet support)
D = ieeg_common(edfPath, startSec, endSec, 'PadSec', 3, 'ApplyNotch', applyNotch);
fs = D.fs;
[data, labels] = ieeg_reref(D.data, D.labels, referencing, wmRef);

% Expand shank letters to all recorded contacts (primes auto-included)
if ~isempty(shanks)
    channels = expandShanks(labels, shanks);
    fprintf('Shanks %s -> %d recorded contacts.\n', strjoin(shanks,','), numel(channels));
end
assert(~isempty(channels), 'No channels to analyze (check shanks/channels settings).');
if numel(channels) > 20
    fprintf(['Running %d channels x 2 figures. EDF is loaded once; each channel is a\n' ...
             'few seconds. Figures are saved to %s and closed as they go.\n'], numel(channels), outDir);
end

%% Saccade onsets -> EDF samples -------------------------------------------
fixPath = fullfile(fixDir, [fixStem '_fix.mat']);
assert(exist(fixPath,'file')==2, 'fix file not found: %s', fixPath);
S = load(fixPath, 'events', 'tobii_ts');
ev = S.events;
sac = ev(ev.type == "saccade", :);
% keep saccades inside the movie
sac = sac(sac.start_s >= 0 & sac.start_s <= info.durationSec, :);

% Movie-onset anchor: tobii_ts(1) (Tobii) == startSec (EDF) is the same instant.
onsetTobiiUs = S.tobii_ts(1);
edfSec  = tobiiToEDF(sac.start_tobii_us, startSec, onsetTobiiUs, fs);
locIdx  = round((edfSec - D.t(1)) * fs) + 1;        % index into D.data columns
allOnsetIdx = locIdx;   % ALL saccade onsets (ungated) — deconvolution needs the full train

win     = round(epochWin(1)*fs) : round(epochWin(2)*fs);
nT      = numel(win);
tt      = win / fs;

% --- Inter-saccade-interval gate (removes overlap-contaminated epochs) ------
% Keep only saccades isolated from their neighbour(s) by >= isiGate seconds.
% 'prev' clears the baseline; 'next' clears the response; 'both' isolates fully.
t0      = sac.start_s(:);                 % saccade onset (s from movie onset), sorted
gapPrev = [Inf; diff(t0)];                % time since previous saccade
gapNext = [diff(t0); Inf];                % time until next saccade
if isiGate <= 0
    gateMask = true(numel(t0),1);
else
    switch lower(gateSide)
        case 'prev', gateMask = gapPrev >= isiGate;
        case 'next', gateMask = gapNext >= isiGate;
        case 'both', gateMask = gapPrev >= isiGate & gapNext >= isiGate;
        otherwise,   error('gateSide must be ''prev'', ''next'', or ''both''');
    end
end

% drop saccades whose epoch would fall outside the loaded data
edgeMask = (locIdx + win(1) >= 1) & (locIdx + win(end) <= size(data,2));
keep     = gateMask & edgeMask;
locIdx   = locIdx(keep);

fprintf('Saccades: %d in movie -> %d pass %s gate (>=%.2fs) -> %d after edge drop\n', ...
    numel(t0), sum(gateMask), gateSide, isiGate, numel(locIdx));
if numel(locIdx) < 50
    warning(['Only %d saccades after gating; ITPC chance floor ~%.3f. ' ...
        'Consider smaller isiGate or gateSide=''prev''.'], ...
        numel(locIdx), sqrt(pi/4/max(numel(locIdx),1)));
end

%% TFR setup ----------------------------------------------------------------
freqs   = logspace(log10(freqRange(1)), log10(freqRange(2)), nFreq);
if isscalar(nCycles)
    nCyc = repmat(nCycles, 1, nFreq);          % fixed cycles (lab convention)
else
    nCyc = linspace(nCycles(1), nCycles(2), nFreq);   % variable across frequency
end
baseMask= tt >= baseWin(1) & tt <= baseWin(2);
thMask  = freqs >= thetaBand(1) & freqs <= thetaBand(2);

if ~exist(outDir,'dir'), mkdir(outDir); end
results = struct('channel',{},'powerDB',{},'itpc',{},'freqs',{},'t',{},'nTrials',{}, ...
    'erp',{},'erpSem',{},'thetaAvg',{},'thetaSem',{},'surrogate',{},'deconv',{});

%% Per-channel analysis -----------------------------------------------------
for kc = 1:numel(channels)
    ci = find(strcmp(labels, channels{kc}), 1);
    if isempty(ci)
        warning('Channel "%s" not found after %s referencing — skipping', channels{kc}, referencing);
        continue;
    end
    sig = data(ci, :);
    if any(~isfinite(sig))
        warning('Channel "%s" has NaN/Inf — skipping', channels{kc}); continue;
    end
    fprintf('Channel %s: %d freqs x %d trials...\n', channels{kc}, nFreq, numel(locIdx));

    % theta-band-filtered continuous trace (zero-phase, SOS for stability)
    thetaSig = bandpassTheta(sig, fs, thetaBand);

    % collect broadband and theta epochs (baseline-subtracted) for the ERP figure
    Ntr    = numel(locIdx);
    rawEp  = zeros(Ntr, nT);
    thEp   = zeros(Ntr, nT);
    for it = 1:Ntr
        idx = locIdx(it) + win;
        r = sig(idx);      rawEp(it,:) = r - mean(r(baseMask));
        h = thetaSig(idx); thEp(it,:)  = h - mean(h(baseMask));
    end

    sumP    = zeros(nFreq, nT);       % power accumulator (for the average)
    sumE    = zeros(nFreq, nT);       % phase accumulator (complex, for ITPC)
    trBaseMu = zeros(nFreq, Ntr);     % per-trial baseline mean power (per freq)
    trBaseSd = zeros(nFreq, Ntr);     % per-trial baseline std of power (per freq)
    for fi = 1:nFreq
        an = morletAnalytic(sig, fs, freqs(fi), nCyc(fi));   % 1 x Nsamples complex
        pw = abs(an).^2; ph = angle(an);
        for it = 1:Ntr
            idx = locIdx(it) + win;
            epPw = pw(idx);
            sumP(fi,:) = sumP(fi,:) + epPw;
            sumE(fi,:) = sumE(fi,:) + exp(1i*ph(idx));
            trBaseMu(fi,it) = mean(epPw(baseMask));
            trBaseSd(fi,it) = std(epPw(baseMask));
        end
    end
    avgP  = sumP / Ntr;
    itpc  = abs(sumE) / Ntr;

    % power normalization: dB ratio, or z-score (SDs from baseline across trials)
    switch lower(powerNorm)
        case 'db'
            base   = mean(avgP(:, baseMask), 2);            % per-freq baseline mean
            powNorm = 10*log10(avgP ./ base);
            powUnit = 'dB vs baseline';
        case 'zscore'
            bMu = mean(trBaseMu, 2);                        % per-freq baseline mean (avg over trials)
            bSd = mean(trBaseSd, 2);                        % per-freq baseline std  (avg over trials)
            powNorm = (avgP - bMu) ./ bSd;                  % SDs from baseline
            powUnit = 'z (SD from baseline)';
        otherwise
            error('powerNorm must be ''db'' or ''zscore''');
    end
    powDB = powNorm;   % keep variable name downstream; units carried in powUnit

    % broadband ERP and theta average (+ SEM across saccades)
    erp    = mean(rawEp, 1);   erpSem = std(rawEp, 0, 1) / sqrt(Ntr);
    thAvg  = mean(thEp,  1);   thSem  = std(thEp,  0, 1) / sqrt(Ntr);

    % --- Stage 1: circular-shift surrogate null for theta ITPC & power at t=0 ---
    surr = struct('p_itpc',NaN,'p_pow',NaN,'obs_itpc',NaN,'obs_pow',NaN, ...
                  'null_itpc',[],'null_pow',[],'pow_dir','','pow_dB',NaN);
    if runSurrogate
        surr = surrogateThetaTest(thetaSig, locIdx, win, baseMask, tt, ...
                                  size(data,2), nSurrogate, powerNorm);
        fprintf('   surrogate: theta ITPC p=%.3f | theta power p=%.3f (%s, %+.2f %s)\n', ...
            surr.p_itpc, surr.p_pow, surr.pow_dir, surr.pow_dB, ...
            ternary(strcmpi(powerNorm,'zscore'),'z','dB'));
    end

    % --- Stage 2: overlap-corrected response (deconvolution) -------------------
    dec = struct('t',[],'erp',[],'theta',[],'method','');
    if runDeconv
        dec = deconvResponse(sig, thetaSig, allOnsetIdx, fs, deconvWin, baseWin);
        fprintf('   deconvolution: %s\n', dec.method);
    end

    results(end+1) = struct('channel',channels{kc},'powerDB',powDB, ...
        'itpc',itpc,'freqs',freqs,'t',tt,'nTrials',Ntr, ...
        'erp',erp,'erpSem',erpSem,'thetaAvg',thAvg,'thetaSem',thSem, ...
        'surrogate',surr,'deconv',dec); %#ok<SAGROW>

    fh1 = plotChannel(channels{kc}, subID, block, movieNum, referencing, ...
        tt, freqs, powDB, itpc, thMask, thetaBand, Ntr, outDir, powUnit);
    fh2 = plotTraces(channels{kc}, subID, block, movieNum, referencing, ...
        tt, erp, erpSem, thAvg, thSem, thetaBand, Ntr, outDir);
    fh3 = []; fh5 = [];
    if runDeconv
        fh3 = plotDeconv(channels{kc}, subID, block, movieNum, referencing, ...
            dec, tt, erp, thAvg, thetaBand, Ntr, outDir);
        % ISI-split diagnostic: does the deconvolved kernel look like the
        % long-ISI naive average (clean) rather than the short-ISI one (leaky)?
        if runDeconvDiag && ~isempty(dec.erp)
            fh5 = plotDeconvDiagnostic(channels{kc}, subID, block, movieNum, referencing, ...
                sig, thetaSig, allOnsetIdx, win, baseMask, fs, tt, dec, thetaBand, outDir);
        end
    end
    fh4 = [];
    if runRawEpochs
        fh4 = plotRawEpochs(channels{kc}, subID, block, movieNum, referencing, ...
            tt, rawEp, erp, Ntr, outDir, rawEpochNorm, baseMask);
    end
    if closeFigures
        close(fh1); close(fh2);
        if ~isempty(fh3), close(fh3); end
        if ~isempty(fh4), close(fh4); end
        if ~isempty(fh5), close(fh5); end
    end
end

%% Save ---------------------------------------------------------------------
save(fullfile(outDir, sprintf('%s_b%d_m%d_saccade_theta.mat', subID, block, movieNum)), ...
    'results', 'channels', 'referencing', 'epochWin', 'baseWin', 'thetaBand', 'freqRange');
fprintf('Saved -> %s\n', fullfile(outDir, sprintf('%s_b%d_m%d_saccade_theta.mat', subID, block, movieNum)));

%% ======================= local functions ================================
function an = morletAnalytic(sig, fs, f, nCyc)
% Complex analytic signal from Morlet convolution (FFT-based, 'same' length).
sigma = nCyc/(2*pi*f);
tw = -3*sigma:1/fs:3*sigma;
w  = exp(2i*pi*f*tw) .* exp(-tw.^2/(2*sigma^2));
w  = w / sqrt(sum(abs(w).^2));            % energy-normalize
n  = numel(sig) + numel(w) - 1;
A  = ifft(fft(sig, n) .* fft(w, n));
start = floor(numel(w)/2) + 1;
an = A(start : start + numel(sig) - 1);
end

function fh = plotChannel(ch, subID, block, movieNum, ref, tt, freqs, powDB, itpc, thMask, thetaBand, Ntr, outDir, powUnit)
if nargin < 15, powUnit = 'dB vs baseline'; end
fh = figure('Color','w','Position',[80 80 1000 800], 'Name', sprintf('%s %s saccade-theta', subID, ch));
% power TFR
ax1 = subplot(3,1,1);
imagesc(tt, 1:numel(freqs), powDB); axis xy;
set(ax1,'YTick',1:6:numel(freqs),'YTickLabel',round(freqs(1:6:end)));
xline(0,'k--'); cb=colorbar; cb.Label.String=['power (' powUnit ')'];
clim([-1 1]*max(abs(prctile(powDB(:),[2 98]))));
ylabel('Freq (Hz)'); title(sprintf('%s b%d m%d — %s (%s) — saccade-locked power (n=%d)', ...
    subID, block, movieNum, ch, ref, Ntr), 'Interpreter','none');
% ITPC
ax2 = subplot(3,1,2);
imagesc(tt, 1:numel(freqs), itpc); axis xy;
set(ax2,'YTick',1:6:numel(freqs),'YTickLabel',round(freqs(1:6:end)));
xline(0,'k--'); cb2=colorbar; cb2.Label.String='ITPC';
ylabel('Freq (Hz)'); title('Phase reset (ITPC)');
% theta time courses
ax3 = subplot(3,1,3);
yyaxis left;  plot(tt, mean(powDB(thMask,:),1), 'LineWidth',1.2); ylabel(['theta power (' powUnit ')']);
yyaxis right; plot(tt, mean(itpc(thMask,:),1),  'LineWidth',1.2); ylabel('theta ITPC');
xline(0,'k--'); grid on; xlabel('time from saccade onset (s)');
title(sprintf('Theta band %g–%g Hz', thetaBand(1), thetaBand(2)));
linkaxes([ax1 ax2 ax3],'x'); xlim([tt(1) tt(end)]);

png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_saccade_theta.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function y = bandpassTheta(sig, fs, band)
% Zero-phase theta bandpass. 4th-order Butterworth via SOS (stable at high fs),
% with a plain [b,a] fallback for older MATLAB.
try
    [z,p,k] = butter(4, band/(fs/2), 'bandpass');
    sos = zp2sos(z,p,k);
    y = filtfilt(sos, 1, sig);
catch
    [b,a] = butter(4, band/(fs/2), 'bandpass');
    y = filtfilt(b, a, sig);
end
end

function fh = plotTraces(ch, subID, block, movieNum, ref, tt, erp, erpSem, thAvg, thSem, thetaBand, Ntr, outDir)
% Companion figure: broadband saccade-locked ERP and theta-filtered average,
% each with a +/- SEM band. Baseline-subtracted per epoch.
fh = figure('Color','w','Position',[100 100 900 650], ...
    'Name', sprintf('%s %s saccade traces', subID, ch));

ax1 = subplot(2,1,1);
shadedBand(tt, erp, erpSem, [0 0.2 0.6]); hold on;
plot(tt, erp, 'Color', [0 0.2 0.6], 'LineWidth', 1.4);
xline(0,'k--'); yline(0,'-','Color',[.7 .7 .7]);
ylabel('voltage (\muV)'); grid on;
title(sprintf('%s b%d m%d — %s (%s) — saccade-locked ERP (broadband, n=%d)', ...
    subID, block, movieNum, ch, ref, Ntr), 'Interpreter','none');

ax2 = subplot(2,1,2);
shadedBand(tt, thAvg, thSem, [0.75 0.25 0]); hold on;
plot(tt, thAvg, 'Color', [0.75 0.25 0], 'LineWidth', 1.4);
xline(0,'k--'); yline(0,'-','Color',[.7 .7 .7]);
ylabel('voltage (\muV)'); xlabel('time from saccade onset (s)'); grid on;
title(sprintf('Theta-filtered average (%g–%g Hz)', thetaBand(1), thetaBand(2)));

linkaxes([ax1 ax2],'x'); xlim([tt(1) tt(end)]);
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_saccade_traces.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function shadedBand(t, m, e, c)
% Filled +/- SEM band.
t = t(:)'; m = m(:)'; e = e(:)';
fill([t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha', 0.20, ...
     'EdgeColor', 'none', 'HandleVisibility','off');
end

function chans = expandShanks(labels, shanks)
% Return all recorded contacts whose shank base letter is in `shanks`.
% Handles primed shanks (e.g. B' vs B) and sorts by shank then contact number.
want  = upper(string(shanks(:)'));
sh    = strings(numel(labels),1);
num   = nan(numel(labels),1);
for i = 1:numel(labels)
    % parse shank+number at the START of the label so this works for single
    % contacts ('B3') and bipolar pairs ('B3-B4', "B'3-B'4") alike
    tok = regexp(labels{i}, '^([A-Za-z]+''?)(\d+)', 'tokens', 'once');
    if ~isempty(tok), sh(i) = tok{1}; num(i) = str2double(tok{2}); end
end
base = erase(sh, "'");                          % strip prime -> base letter(s)
keep = ismember(upper(base), want) & sh ~= "";
idx  = find(keep);
T    = table(sh(idx), num(idx), labels(idx), 'VariableNames', {'sh','n','lab'});
T    = sortrows(T, {'sh','n'});                 % unprimed and primed grouped, in contact order
chans = reshape(cellstr(T.lab), 1, []);
end

function s = surrogateThetaTest(thetaSig, locIdx, win, baseMask, tt, nSamp, nSurr, powerNorm)
% Circular-shift surrogate null for theta ITPC and theta power at t=0.
% Preserves the exact saccade sequence (and thus ISI structure / rhythmicity);
% only the alignment to the neural data is randomized. Answers: does the real
% theta ITPC/power at saccade onset exceed what rhythmic saccade timing alone
% produces?  p = fraction of surrogates >= observed (with +1 smoothing).
an   = hilbertAnalytic(thetaSig);         % analytic theta signal (1 x nSamp)
ph   = angle(an);  pw = abs(an).^2;
i0   = find(tt >= 0, 1);                   % index of t=0 in the epoch
mkPow = @(idxset) localThetaMetrics(ph, pw, idxset, win, baseMask, i0, powerNorm);
[obsIt, obsPo] = mkPow(locIdx);
lo = max(win)+1; hi = nSamp - max(abs(win)) - 1;    % shift range keeps epochs in-bounds
nullIt = zeros(nSurr,1); nullPo = zeros(nSurr,1);
for k = 1:nSurr
    sh = randi([lo hi]);
    shifted = mod(locIdx - 1 + sh, nSamp) + 1;       % circular shift, wrap in movie
    shifted = shifted(shifted+win(1) >= 1 & shifted+win(end) <= nSamp);
    [nullIt(k), nullPo(k)] = mkPow(shifted);
end
s.obs_itpc  = obsIt;  s.obs_pow = obsPo;
s.null_itpc = nullIt; s.null_pow = nullPo;
% ITPC is one-sided (a reset can only increase phase concentration)
s.p_itpc = (sum(nullIt >= obsIt) + 1) / (nSurr + 1);
% Power is TWO-SIDED: the saccade-locked change could be a decrease OR increase.
% p = fraction of surrogates at least as extreme (either tail) as observed,
% measured from the null center; sign reported separately.
nullCtr  = median(nullPo);
obsDev   = abs(obsPo - nullCtr);
s.p_pow  = (sum(abs(nullPo - nullCtr) >= obsDev) + 1) / (nSurr + 1);
if obsPo >= nullCtr, s.pow_dir = 'increase'; else, s.pow_dir = 'decrease'; end
s.pow_dB = obsPo;                 % observed theta power at t=0 (dB vs baseline)
end

function [itpc0, pow0] = localThetaMetrics(ph, pw, idxset, win, baseMask, i0, powerNorm)
% ITPC and baseline-normalized theta power at t=0.
% Power normalization matches the main TFR: 'db' (ratio) or 'zscore' (SDs from
% baseline, using per-trial baseline mean/std averaged across trials).
E = 0; P = zeros(1, numel(win));
bMu = 0; bSd = 0; n = numel(idxset);
for s = idxset(:)'
    idx = s + win;
    epPw = pw(idx);
    E = E + exp(1i*ph(idx));
    P = P + epPw;
    bMu = bMu + mean(epPw(baseMask));
    bSd = bSd + std(epPw(baseMask));
end
E = E / n; P = P / n; bMu = bMu / n; bSd = bSd / n;
itpc0 = abs(E(i0));
if strcmpi(powerNorm, 'zscore')
    pow0 = (P(i0) - bMu) / bSd;
else
    pow0 = 10*log10(P(i0) / mean(P(baseMask)));
end
end

function an = hilbertAnalytic(x)
% Analytic signal via FFT (Hilbert); robust, no toolbox dependency.
n = numel(x); X = fft(x);
h = zeros(1,n);
if mod(n,2)==0, h([1 n/2+1])=1; h(2:n/2)=2; else, h(1)=1; h(2:(n+1)/2)=2; end
an = ifft(X .* h);
end

function dec = deconvResponse(sig, thetaSig, onsetIdx, fs, deconvWin, baseWin)
% Overlap-corrected saccade response by linear deconvolution.
% Uses the unfold toolbox if installed; otherwise a self-contained least-squares
% Toeplitz deconvolution (verified to recover single-event kernels).
lags = round(deconvWin(1)*fs) : round(deconvWin(2)*fs);
tK   = lags / fs;
if exist('uf_designmat','file') == 2 || exist('unfold','file') == 2
    dec = deconvUnfold(sig, thetaSig, onsetIdx, fs, lags, tK, baseWin);
    if ~isempty(dec.erp), return; end   % fall through to built-in if unfold path failed
end
dec = deconvBuiltin(sig, thetaSig, onsetIdx, lags, tK, baseWin);
end

function dec = deconvBuiltin(sig, thetaSig, onsetIdx, lags, tK, baseWin)
% Self-contained least-squares deconvolution (no toolbox).
N = numel(sig); K = numel(lags);
onset = zeros(N,1); onset(onsetIdx(onsetIdx>=1 & onsetIdx<=N)) = 1;
% design matrix X (N x K): column j is onset shifted by lags(j)
X = zeros(N, K);
for j = 1:K
    l = lags(j);
    if l >= 0, X(l+1:N, j) = onset(1:N-l);
    else,      X(1:N+l, j) = onset(-l+1:N); end
end
kernErp = X \ sig(:);          % least-squares kernel (broadband)
kernTh  = X \ thetaSig(:);     % least-squares kernel (theta-filtered)
bmask = tK >= baseWin(1) & tK <= baseWin(2);
if any(bmask)
    kernErp = kernErp - mean(kernErp(bmask));
    kernTh  = kernTh  - mean(kernTh(bmask));
end
dec = struct('t',tK,'erp',kernErp(:)','theta',kernTh(:)','method','built-in least-squares');
end

function dec = deconvUnfold(sig, thetaSig, onsetIdx, fs, lags, tK, baseWin) %#ok<INUSL>
% Overlap-corrected saccade response using the unfold toolbox.
% Fits an intercept-only rERP (y ~ 1) with time expansion over deconvWin,
% recovering the average saccade kernel while correcting for overlap from
% neighbouring saccades. Broadband and theta go in as two "channels" so a
% single design solve gives both kernels. Returns empty erp/theta on failure
% so the caller falls through to the built-in least-squares path.
dec = struct('t',tK,'erp',[],'theta',[],'method','unfold rERP (y~1)');
if exist('uf_designmat','file') ~= 2
    dec.method = 'unfold not on path -> built-in';
    return;
end

N = numel(sig);
onsetIdx = onsetIdx(onsetIdx >= 1 & onsetIdx <= N);
if isempty(onsetIdx)
    dec.method = 'unfold: no valid onsets -> built-in';
    return;
end

try
    % --- Minimal EEGLAB-style struct (continuous, 2 channels) --------------
    EEG = eeg_emptyset_local();
    EEG.data     = [sig(:)'; thetaSig(:)'];             % 2 x N
    EEG.srate    = fs;
    EEG.pnts     = N;
    EEG.nbchan   = 2;
    EEG.trials   = 1;
    EEG.xmin     = 0;
    EEG.xmax     = (N-1)/fs;
    EEG.times    = (0:N-1)/fs * 1000;                   % ms, EEGLAB convention
    EEG.chanlocs = struct('labels', {'broadband','theta'});
    EEG.setname  = 'saccade_deconv';

    % One 'saccade' event per onset; latency is 1-based sample index
    lat = num2cell(double(onsetIdx(:)'));
    typ = repmat({'saccade'}, 1, numel(onsetIdx));
    EEG.event   = struct('type', typ, 'latency', lat);
    EEG.urevent = EEG.event;

    % --- Unfold pipeline: design -> time-expand -> fit -> condense ---------
    deconvWin = [tK(1) tK(end)];                        % seconds
    EEG = uf_designmat(EEG, 'eventtypes', {'saccade'}, 'formula', 'y ~ 1');
    EEG = uf_timeexpandDesignmat(EEG, 'timelimits', deconvWin);
    EEG = uf_glmfit(EEG);
    ufr = uf_condense(EEG);

    % --- Extract intercept kernels for each channel ------------------------
    % ufr.beta is (nchan x ntime x npredictor); with y ~ 1 there is one
    % predictor per event type (the saccade intercept).
    kernErp = squeeze(ufr.beta(1, :, 1));
    kernTh  = squeeze(ufr.beta(2, :, 1));

    % Unfold picks its own sample grid inside timelimits; resample onto the
    % caller's tK so the plot lines up with the naive average.
    tU = ufr.times(:)';
    if numel(tU) ~= numel(tK) || max(abs(tU - tK)) > 1e-9
        kernErp = interp1(tU, kernErp, tK, 'linear', 'extrap');
        kernTh  = interp1(tU, kernTh,  tK, 'linear', 'extrap');
    end

    % --- Baseline correction (matches deconvBuiltin) -----------------------
    bmask = tK >= baseWin(1) & tK <= baseWin(2);
    if any(bmask)
        kernErp = kernErp - mean(kernErp(bmask));
        kernTh  = kernTh  - mean(kernTh(bmask));
    end

    dec.erp   = kernErp(:)';
    dec.theta = kernTh(:)';
catch ME
    dec.erp    = [];
    dec.theta  = [];
    dec.method = sprintf('unfold failed (%s) -> built-in', ME.message);
end
end

function EEG = eeg_emptyset_local()
% Tiny stand-in for EEGLAB's eeg_emptyset(). Unfold only reads a handful of
% fields but is picky about them existing; this initializes what it touches.
EEG = struct( ...
    'setname','','filename','','filepath','','subject','','group','','condition','','session',[], ...
    'comments','','nbchan',0,'trials',1,'pnts',0,'srate',1,'xmin',0,'xmax',0,'times',[], ...
    'data',[],'icaact',[],'icawinv',[],'icasphere',[],'icaweights',[],'icachansind',[], ...
    'chanlocs',[],'urchanlocs',[],'chaninfo',[],'ref','','event',[],'urevent',[], ...
    'eventdescription',{{}},'epoch',[],'epochdescription',{{}},'reject',[],'stats',[], ...
    'specdata',[],'specicaact',[],'splinefile','','icasplinefile','','dipfit',[], ...
    'history','','saved','no','etc',[]);
end

function fh = plotDeconv(ch, subID, block, movieNum, ref, dec, tt, erp, thAvg, thetaBand, Ntr, outDir)
% Overlap-corrected kernel vs naive average, broadband and theta.
fh = figure('Color','w','Position',[120 120 900 650], ...
    'Name', sprintf('%s %s deconv', subID, ch));
ax1 = subplot(2,1,1);
plot(tt, erp, 'Color',[.6 .6 .6], 'LineWidth',1); hold on;
plot(dec.t, dec.erp, 'Color',[0 0.2 0.6], 'LineWidth',1.6);
xline(0,'k--'); yline(0,'-','Color',[.8 .8 .8]); grid on;
legend({'naive average','deconvolved'},'Location','best');
ylabel('voltage (\muV)');
title(sprintf('%s b%d m%d — %s (%s) — overlap-corrected ERP (n=%d, %s)', ...
    subID, block, movieNum, ch, ref, Ntr, dec.method), 'Interpreter','none');
ax2 = subplot(2,1,2);
plot(tt, thAvg, 'Color',[.85 .7 .5], 'LineWidth',1); hold on;
plot(dec.t, dec.theta, 'Color',[0.75 0.25 0], 'LineWidth',1.6);
xline(0,'k--'); yline(0,'-','Color',[.8 .8 .8]); grid on;
legend({'naive theta avg','deconvolved theta'},'Location','best');
ylabel('voltage (\muV)'); xlabel('time from saccade onset (s)');
title(sprintf('Theta %g–%g Hz: naive vs overlap-corrected', thetaBand(1), thetaBand(2)));
linkaxes([ax1 ax2],'x');
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_deconv.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function fh = plotRawEpochs(ch, subID, block, movieNum, ref, tt, rawEp, erp, Ntr, outDir, rawNorm, baseMask)
% Raw (post-notch, referenced) single-trial epochs shown two ways: an ERP-image
% and a faint single-trial overlay, with the average on top of both.
% rawNorm: 'uv' (baseline-subtracted microvolts) | 'zscore' (each trial divided
% by its own std, for comparing shape when trial amplitudes differ widely).
if nargin < 11 || isempty(rawNorm), rawNorm = 'uv'; end
if strcmpi(rawNorm, 'zscore')
    ep = (rawEp - mean(rawEp(:,baseMask),2)) ./ std(rawEp,0,2);
    avgTrace = mean(ep,1); unitStr = 'z (per-trial)';
else
    ep = rawEp; avgTrace = erp; unitStr = '\muV';
end
fh = figure('Color','w','Position',[120 120 1000 900], ...
    'Name', sprintf('%s %s raw epochs', subID, ch));

% --- ERP-image: trials x time heatmap -------------------------------------
ax1 = subplot(3,1,1);
imagesc(tt, 1:Ntr, ep);
clim([-1 1] * prctile(abs(ep(:)), 98));
colormap(ax1, redblueLocal()); cb = colorbar; cb.Label.String = unitStr;
xline(0,'k--','LineWidth',1);
ylabel('saccade (trial #)');
title(sprintf('%s b%d m%d — %s (%s) — raw epochs (post-notch, n=%d, %s)', ...
    subID, block, movieNum, ch, ref, Ntr, unitStr), 'Interpreter','none');

% --- single-trial line overlay --------------------------------------------
ax2 = subplot(3,1,2); hold on;
step = max(1, round(Ntr/150));
for it = 1:step:Ntr
    plot(tt, ep(it,:), 'Color', [0 0 0 0.06], 'LineWidth', 0.5);
end
plot(tt, avgTrace, 'r', 'LineWidth', 1.6);
xline(0,'k--'); yline(0,'-','Color',[.7 .7 .7]);
ylim([-1 1]*prctile(abs(ep(:)),99));
ylabel(unitStr); title('Single-trial overlay (red = average)');

% --- average alone --------------------------------------------------------
ax3 = subplot(3,1,3);
plot(tt, avgTrace, 'r', 'LineWidth', 1.6); hold on;
xline(0,'k--'); yline(0,'-','Color',[.7 .7 .7]); grid on;
xlabel('time from saccade onset (s)'); ylabel(unitStr); title('Average');

linkaxes([ax2 ax3],'x'); xlim([tt(1) tt(end)]);
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_raw_epochs.png', subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end

function cmap = redblueLocal(n)
% Diverging blue-white-red colormap centered at 0.
if nargin < 1, n = 256; end
half = floor(n/2);
top = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1)];
bot = [ones(half,1), linspace(1,0,half)', linspace(1,0,half)'];
cmap = [top; bot];
end

function fh = plotDeconvDiagnostic(ch, subID, block, movieNum, ref, ...
    sig, thetaSig, allOnsetIdx, win, baseMask, fs, tt, dec, thetaBand, outDir)
% ISI-split diagnostic for the deconvolution.
% Splits saccades by their preceding ISI (tertiles), then plots short-ISI,
% long-ISI, and all-saccade naive averages against the deconvolved kernel
% for broadband and theta. Interpretation:
%   deconv tracks long-ISI, departs from short-ISI  -> overlap removed
%   deconv tracks all/short-ISI (contaminated shape) -> deconv not helping
%   flat deconv baseline when short-ISI baseline is not -> baseline cleaned
allOnsetIdx = double(allOnsetIdx(:));      % column, canonical shape
onset_s = allOnsetIdx / fs;
isiPrev = [Inf; diff(onset_s)];            % column

finiteISI = isiPrev(isfinite(isiPrev));
if numel(finiteISI) < 6
    fh = []; return;   % not enough saccades to split
end
qs   = quantile(finiteISI, [0.33 0.67]);
shortMask = isiPrev < qs(1);               % column
longMask  = isiPrev > qs(2);               % column

N = numel(sig);
valid = (allOnsetIdx + win(1) >= 1) & (allOnsetIdx + win(end) <= N);   % column

[erpS, thS] = avgEpochs(sig, thetaSig, allOnsetIdx(shortMask & valid), win, baseMask);
[erpL, thL] = avgEpochs(sig, thetaSig, allOnsetIdx(longMask  & valid), win, baseMask);
[erpA, thA] = avgEpochs(sig, thetaSig, allOnsetIdx(valid),             win, baseMask);
nS = sum(shortMask & valid); nL = sum(longMask & valid); nA = sum(valid);

fh = figure('Color','w','Position',[100 100 1000 750], ...
    'Name', sprintf('%s %s deconv diagnostic', subID, ch));

% --- broadband -------------------------------------------------------------
ax1 = subplot(2,1,1); hold on;
plot(tt, erpS, 'Color',[.85 .3 .3], 'LineWidth',1.2);
plot(tt, erpL, 'Color',[.2 .55 .2], 'LineWidth',1.2);
plot(tt, erpA, 'Color',[.5 .5 .5], 'LineWidth',1.0, 'LineStyle',':');
plot(dec.t, dec.erp, 'k', 'LineWidth',1.8);
xline(0,'k--'); yline(0,'-','Color',[.8 .8 .8]); grid on;
legend({sprintf('short ISI (<%.2fs, n=%d)', qs(1), nS), ...
        sprintf('long ISI (>%.2fs, n=%d)',  qs(2), nL), ...
        sprintf('all saccades (n=%d)', nA), ...
        'deconvolved kernel'}, 'Location','best');
ylabel('voltage (\muV)');
title(sprintf('%s b%d m%d - %s (%s) - ISI-split diagnostic (broadband)', ...
    subID, block, movieNum, ch, ref), 'Interpreter','none');

% --- theta -----------------------------------------------------------------
ax2 = subplot(2,1,2); hold on;
plot(tt, thS, 'Color',[.85 .3 .3], 'LineWidth',1.2);
plot(tt, thL, 'Color',[.2 .55 .2], 'LineWidth',1.2);
plot(tt, thA, 'Color',[.5 .5 .5], 'LineWidth',1.0, 'LineStyle',':');
plot(dec.t, dec.theta, 'k', 'LineWidth',1.8);
xline(0,'k--'); yline(0,'-','Color',[.8 .8 .8]); grid on;
legend({'short ISI','long ISI','all','deconvolved'},'Location','best');
ylabel('voltage (\muV)'); xlabel('time from saccade onset (s)');
title(sprintf('Theta-filtered %g-%g Hz', thetaBand(1), thetaBand(2)));

linkaxes([ax1 ax2],'x'); xlim([tt(1) tt(end)]);
png = fullfile(outDir, sprintf('%s_b%d_m%d_%s_deconv_diagnostic.png', ...
    subID, block, movieNum, regexprep(ch,'[^A-Za-z0-9]','_')));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
end

function [erp, th] = avgEpochs(sig, thetaSig, onsets, win, baseMask)
% Simple per-epoch baseline-subtracted average of broadband and theta signals.
if isempty(onsets), erp = nan(1,numel(win)); th = erp; return; end
nT = numel(onsets); nS = numel(win);
E = zeros(nT, nS); T = zeros(nT, nS);
for it = 1:nT
    idx = onsets(it) + win;
    r = sig(idx);      E(it,:) = r - mean(r(baseMask));
    h = thetaSig(idx); T(it,:) = h - mean(h(baseMask));
end
erp = mean(E,1); th = mean(T,1);
end
