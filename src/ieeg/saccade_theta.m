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
referencing = 'monopolar';        % 'monopolar' | 'median' (CMR) | 'bipolar' | 'laplacian'
applyNotch  = true;

epochWin    = [-0.5 0.5];         % s around saccade onset
baseWin     = [-0.4 -0.1];        % s, baseline for power normalization
isiGate     = 0.3;                % s — min inter-saccade interval to keep (0 = off)
gateSide    = 'prev';             % 'prev' | 'next' | 'both' — which neighbour must be clear
freqRange   = [2 30];             % Hz
nFreq       = 40;                 % log-spaced frequencies
nCyclesRange= [3 8];              % Morlet cycles: low-freq -> high-freq
thetaBand   = [4 8];              % Hz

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
[data, labels] = ieeg_reref(D.data, D.labels, referencing);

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
nCyc    = linspace(nCyclesRange(1), nCyclesRange(2), nFreq);
baseMask= tt >= baseWin(1) & tt <= baseWin(2);
thMask  = freqs >= thetaBand(1) & freqs <= thetaBand(2);

if ~exist(outDir,'dir'), mkdir(outDir); end
results = struct('channel',{},'powerDB',{},'itpc',{},'freqs',{},'t',{},'nTrials',{}, ...
    'erp',{},'erpSem',{},'thetaAvg',{},'thetaSem',{});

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

    sumP = zeros(nFreq, nT);          % power accumulator
    sumE = zeros(nFreq, nT);          % phase accumulator (complex)
    for fi = 1:nFreq
        an = morletAnalytic(sig, fs, freqs(fi), nCyc(fi));   % 1 x Nsamples complex
        pw = abs(an).^2; ph = angle(an);
        for s = locIdx(:)'
            idx = s + win;
            sumP(fi,:) = sumP(fi,:) + pw(idx);
            sumE(fi,:) = sumE(fi,:) + exp(1i*ph(idx));
        end
    end
    avgP  = sumP / Ntr;
    base  = mean(avgP(:, baseMask), 2);                 % per-freq baseline
    powDB = 10*log10(avgP ./ base);
    itpc  = abs(sumE) / Ntr;

    % broadband ERP and theta average (+ SEM across saccades)
    erp    = mean(rawEp, 1);   erpSem = std(rawEp, 0, 1) / sqrt(Ntr);
    thAvg  = mean(thEp,  1);   thSem  = std(thEp,  0, 1) / sqrt(Ntr);

    results(end+1) = struct('channel',channels{kc},'powerDB',powDB, ...
        'itpc',itpc,'freqs',freqs,'t',tt,'nTrials',Ntr, ...
        'erp',erp,'erpSem',erpSem,'thetaAvg',thAvg,'thetaSem',thSem); %#ok<SAGROW>

    fh1 = plotChannel(channels{kc}, subID, block, movieNum, referencing, ...
        tt, freqs, powDB, itpc, thMask, thetaBand, Ntr, outDir);
    fh2 = plotTraces(channels{kc}, subID, block, movieNum, referencing, ...
        tt, erp, erpSem, thAvg, thSem, thetaBand, Ntr, outDir);
    if closeFigures, close(fh1); close(fh2); end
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

function fh = plotChannel(ch, subID, block, movieNum, ref, tt, freqs, powDB, itpc, thMask, thetaBand, Ntr, outDir)
fh = figure('Color','w','Position',[80 80 1000 800], 'Name', sprintf('%s %s saccade-theta', subID, ch));
% power TFR
ax1 = subplot(3,1,1);
imagesc(tt, 1:numel(freqs), powDB); axis xy;
set(ax1,'YTick',1:6:numel(freqs),'YTickLabel',round(freqs(1:6:end)));
xline(0,'k--'); cb=colorbar; cb.Label.String='power (dB vs baseline)';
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
yyaxis left;  plot(tt, mean(powDB(thMask,:),1), 'LineWidth',1.2); ylabel('theta power (dB)');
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
