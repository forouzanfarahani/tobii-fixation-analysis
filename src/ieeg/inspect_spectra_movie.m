%% Channel spectra (power across all frequencies) for one MOVIE
%
%  Windows the EDF to a single movie (from film_times), notch-filters,
%  re-references, computes per-channel PSD via Welch, and plots:
%    (1) PSD overlay of all iEEG channels (mean highlighted)
%    (2) one figure per prefix in selectGroups (each contact as its own line)
%  Saves PSDs to a LOCAL folder (outDir below), never the lab share.
%
%  Requires: BioSig (sload), Signal Processing TB.
%  Uses helpers: loadMovieWindow, ieeg_common, ieeg_reref.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
subID        = 'NY703_2';
block        = 1;
movieNum     = 1;
applyNotch   = true;
referencing  = 'median';      % 'monopolar' | 'median' (common median) | 'bipolar' | 'laplacian'
selectGroups = {'B'};         % one figure per electrode prefix
viewBand     = [1 250];       % Hz — PSD x-axis
pwelchSegSec = 4;             % Welch segment length (=> ~0.25 Hz resolution)

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
taskDir  = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
timesDir = 'D:\Data\eyetracking_data\natus_triggers';   % film_times_*.mat live here (separate from the EDF)

%% Movie window + EDF -------------------------------------------------------
[startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum);
fprintf('%s block %d movie %d: [%.1f, %.1f] s (%.1f s)\n', ...
    subID, block, movieNum, startSec, endSec, info.durationSec);

edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
edfPath = fullfile(taskDir, edfName);
if exist(edfPath, 'file') ~= 2
    hits = dir(fullfile(taskDir, '**', edfName));      % fall back to a search
    if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
    assert(~isempty(hits), 'EDF not found: %s (under %s)', edfName, taskDir);
    edfPath = fullfile(hits(1).folder, hits(1).name);
end

D = ieeg_common(edfPath, startSec, endSec, 'PadSec', 0, 'ApplyNotch', applyNotch);
fs = D.fs;
[data, labels] = ieeg_reref(D.data, D.labels, referencing);
fprintf('Referencing: %s — %d channels\n', referencing, numel(labels));

%% PSD (Welch) --------------------------------------------------------------
badFinite = any(~isfinite(data), 2);
good = find(~badFinite);
winSamp = round(pwelchSegSec*fs); overlap = round(winSamp/2);
fprintf('Computing PSD (Welch, %d-s segments, 50%% overlap)...\n', pwelchSegSec);
[pxxGood, f] = pwelch(data(good,:)', winSamp, overlap, [], fs);
pxx = nan(numel(f), numel(labels));
pxx(:, good) = pxxGood;
mView = f>=viewBand(1) & f<=viewBand(2); fView = f(mView);

%% Figure 1 — PSD overlay (all channels) -----------------------------------
figure('Name', sprintf('%s b%d m%d — PSD overlay', subID, block, movieNum), ...
    'Color','w', 'Position',[100 100 1100 600]); hold on;
for c = good(:)'
    plot(fView, 10*log10(pxx(mView,c)), 'Color', [0 0 0 0.10]);
end
plot(fView, 10*log10(mean(pxx(mView,good),2,'omitnan')), 'r', 'LineWidth', 1.5);
set(gca,'XScale','log'); xlim(viewBand);
xlabel('Frequency (Hz)'); ylabel('PSD (dB/Hz)');
title(sprintf('%s — block %d movie %d — PSD per channel (n=%d, %s). Red = mean.', ...
    subID, block, movieNum, numel(good), referencing), 'Interpreter','none');
grid on; box off;

%% Per-group PSD figures ----------------------------------------------------
for g = 1:numel(selectGroups)
    prefix = selectGroups{g};
    ci = find(startsWith(labels, prefix));
    ci = ci(arrayfun(@(c) ~all(isnan(pxx(:,c))), ci));
    if isempty(ci), warning('No channels for prefix "%s".', prefix); continue; end
    figure('Name', sprintf('%s — group %s', subID, prefix), 'Color','w', ...
        'Position',[120 120 1000 600]); hold on;
    cmap = lines(numel(ci));
    for kk = 1:numel(ci)
        plot(fView, 10*log10(pxx(mView,ci(kk))), 'Color', cmap(kk,:), ...
            'DisplayName', labels{ci(kk)});
    end
    set(gca,'XScale','log'); xlim(viewBand);
    xlabel('Frequency (Hz)'); ylabel('PSD (dB/Hz)');
    title(sprintf('%s — %s* channels (%s)', subID, prefix, referencing), 'Interpreter','none');
    legend('show','Location','southwest'); grid on; box off;
end

%% Save (to the local eyetracking folder, NOT the lab share) ----------------
outDir = 'D:\Data\eyetracking_data\ieeg_spectra';
if ~exist(outDir,'dir'), mkdir(outDir); end
outPath = fullfile(outDir, sprintf('%s_movie_b%d_m%d_spectra.mat', subID, block, movieNum));
save(outPath, 'f', 'pxx', 'labels', 'referencing', 'fs', 'startSec', 'endSec', 'viewBand');
fprintf('Saved PSDs -> %s\n', outPath);
