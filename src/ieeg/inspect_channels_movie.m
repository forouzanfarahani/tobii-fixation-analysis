%% Inspect iEEG channel quality for one MOVIE (window from film_times)
%
%  Windows the EDF to a single movie (from '<subID>_film_times_block_<B>_*.mat'),
%  drops non-iEEG channels, notch-filters, computes per-channel quality stats,
%  flags bad channels, and opens ft_databrowser for visual review.
%
%  Requires: BioSig (sload), FieldTrip (ft_databrowser), Signal Processing TB.
%  Uses helpers: loadMovieWindow, ieeg_common  (add this folder to the path).
% -------------------------------------------------------------------------
clear; clc;

%% Settings -----------------------------------------------------------------
subID      = 'NY703';
block      = 1;
movieNum   = 1;
padSec     = 120;     % seconds of padding around the movie window
applyNotch = true;
viewBlock  = 20;      % seconds per screen in ft_databrowser

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
taskDir  = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
timesDir = 'D:\Data\eyetracking_data\natus_triggers';   % film_times_*.mat live here (separate from the EDF)

%% Movie window -------------------------------------------------------------
[startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum);
fprintf('%s block %d movie %d: [%.1f, %.1f] s (%.1f s)\n', ...
    subID, block, movieNum, startSec, endSec, info.durationSec);

%% Locate EDF ---------------------------------------------------------------
edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
edfPath = fullfile(taskDir, edfName);
if exist(edfPath, 'file') ~= 2
    hits = dir(fullfile(taskDir, '**', edfName));      % fall back to a search
    if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
    assert(~isempty(hits), 'EDF not found: %s (under %s)', edfName, taskDir);
    edfPath = fullfile(hits(1).folder, hits(1).name);
end

%% Load + window + exclude + notch -----------------------------------------
D = ieeg_common(edfPath, startSec, endSec, 'PadSec', padSec, 'ApplyNotch', applyNotch);
fs = D.fs; labels = D.labels; data = D.data;

%% Per-channel quality stats ------------------------------------------------
chanStd   = std(data, 0, 2, 'omitnan');
chanRange = max(data, [], 2) - min(data, [], 2);

% Line-noise ratio at 60 Hz vs broadband on a 60-s finite subset
nSub = min(size(data,2), round(60*fs));
line60_dB = nan(numel(labels),1);
finiteCh = find(all(isfinite(data(:,1:nSub)),2));
if ~isempty(finiteCh)
    [pxx, fx] = pwelch(data(finiteCh,1:nSub)', round(fs*2), [], [], fs);
    m60 = fx>=58 & fx<=62; mBB = fx>=1 & fx<=200;
    line60_dB(finiteCh) = 10*log10(sum(pxx(m60,:),1)./sum(pxx(mBB,:),1))';
end

chanStats = table(labels(:), chanStd, chanRange, line60_dB, ...
    'VariableNames', {'label','std','range','line60_dB'});

%% Flag potentially bad channels --------------------------------------------
medStd      = median(chanStd, 'omitnan');
isFlat      = chanStd < 0.05*medStd;
isNoisy     = chanStd > 10*medStd;
isLineHeavy = line60_dB > prctile(line60_dB, 95);
flagged     = isFlat | isNoisy | isLineHeavy;

fprintf('\nFlagged %d/%d channels (flat %d, noisy %d, line %d):\n', ...
    sum(flagged), numel(labels), sum(isFlat), sum(isNoisy), sum(isLineHeavy));
if any(flagged)
    ft = chanStats(flagged,:); [~,o] = sort(ft.std,'descend'); disp(ft(o,:));
end

%% ft_databrowser -----------------------------------------------------------
ft_data = struct('label', {labels}, 'fsample', fs, 'time', {{D.t}}, 'trial', {{data}});
cfg = [];
cfg.viewmode  = 'vertical';
cfg.blocksize = viewBlock;
cfg.ylim      = 'maxabs';
cfg.channel   = 1:min(30, numel(labels));
cfg.event = struct('type', {'movie_on','movie_off'}, ...
    'sample', {round(startSec*fs), round(endSec*fs)}, ...
    'value', {1,2}, 'duration', {0,0}, 'offset', {0,0});
fprintf('\nOpening ft_databrowser — "channel >" to scroll electrodes.\n');
ft_databrowser(cfg, ft_data);
