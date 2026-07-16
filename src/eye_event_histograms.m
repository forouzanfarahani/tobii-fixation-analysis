%% Eye-event distributions: saccade interval, saccade amplitude, fixation duration
%
%  Reads every movie's event table (_fix.mat) in dataDir, and for each subject
%  pools across their movies to build histograms of:
%    1) saccade interval  (onset-to-onset between consecutive saccades, ms)
%    2) saccade amplitude (the 'amplitude' column; units as stored, e.g. px)
%    3) fixation duration (ms)
%  Produces one figure per subject, plus two group-average figures: subjects
%  whose ID starts with 'NY' and subjects whose ID starts with 'H'.
%
%  Group averages are computed PER SUBJECT then averaged (each subject weighted
%  equally, mean +/- SEM across subjects), so a subject with many events does
%  not dominate. Common bin edges (from pooled data) are used so subjects and
%  groups are directly comparable.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
dataDir  = 'D:\Data\eyetracking_data\sac_fix';   % where the *_fix.mat files live
outDir   = 'D:\Data\eyetracking_data\eye_histograms';
nBins    = 40;             % used only where binWidth below is empty
% Bin WIDTHS (ms / px). Set a clean multiple of the tracker frame period to
% avoid a comb/sawtooth artifact from quantized durations. Tobii @120 Hz -> ~8.33
% ms/frame, so 25 ms = 3 frames divides the grid evenly. Empty [] -> use nBins.
intervalBinMs  = 50;       % ms (frame-aligned)
durationBinMs  = 50;       % ms (frame-aligned) — fixes the fixation-duration comb
amplitudeBin   = [];       % px; [] -> nBins (amplitude isn't frame-quantized)
% Fixed bin ranges (leave empty [] to auto-set from the pooled data, robustly)
intervalRange = [0 1000];   % ms
amplitudeRange = [];        % [] -> auto (units depend on your pipeline; often px)
durationRange  = [0 800];   % ms
ampUnit  = 'px';            % label for the amplitude axis

%% Find files and group by subject -----------------------------------------
files = dir(fullfile(dataDir, '*_fix.mat'));
assert(~isempty(files), 'No *_fix.mat files in %s', dataDir);

subID = strings(numel(files),1);
for i = 1:numel(files)
    tok = regexp(files(i).name, '^(.*)_movie_block_\d+_movie_\d+_fix\.mat$', 'tokens', 'once');
    if ~isempty(tok), subID(i) = tok{1}; end
end
valid = subID ~= "";
files = files(valid); subID = subID(valid);
subjects = unique(subID);
fprintf('Found %d files across %d subjects.\n', numel(files), numel(subjects));

%% Collect raw values per subject ------------------------------------------
S = struct('id',{},'interval',{},'amplitude',{},'duration',{});
for s = 1:numel(subjects)
    sid = subjects(s);
    fset = files(subID == sid);
    iv = []; amp = []; dur = [];
    for f = 1:numel(fset)
        E = load(fullfile(fset(f).folder, fset(f).name), 'events');
        if ~isfield(E,'events'), continue; end
        ev = E.events;
        ty = string(ev.type);
        % saccade interval: onset-to-onset within this movie
        sOn = sort(ev.start_s(ty == "saccade"));
        iv  = [iv; diff(sOn)*1000]; %#ok<AGROW>   ms
        % saccade amplitude
        amp = [amp; ev.amplitude(ty == "saccade")]; %#ok<AGROW>
        % fixation duration
        dur = [dur; ev.dur_ms(ty == "fixation")]; %#ok<AGROW>
    end
    S(end+1) = struct('id',sid,'interval',iv(~isnan(iv)), ...
        'amplitude',amp(~isnan(amp)),'duration',dur(~isnan(dur))); %#ok<AGROW>
    fprintf('  %-10s : %d saccades intervals, %d amplitudes, %d fixations\n', ...
        sid, numel(iv), numel(amp), numel(dur));
end

%% Common bin edges (from pooled data if range not fixed) ------------------
edgesIv  = makeEdges(vertcat(S.interval),  intervalRange,  nBins, intervalBinMs);
edgesAmp = makeEdges(vertcat(S.amplitude), amplitudeRange, nBins, amplitudeBin);
edgesDur = makeEdges(vertcat(S.duration),  durationRange,  nBins, durationBinMs);

if ~exist(outDir,'dir'), mkdir(outDir); end

%% Per-subject histograms + figures ----------------------------------------
for s = 1:numel(S)
    hIv  = histcounts(S(s).interval,  edgesIv,  'Normalization','probability');
    hAmp = histcounts(S(s).amplitude, edgesAmp, 'Normalization','probability');
    hDur = histcounts(S(s).duration,  edgesDur, 'Normalization','probability');
    S(s).hIv = hIv; S(s).hAmp = hAmp; S(s).hDur = hDur;

    fh = figure('Color','w','Position',[80 80 1300 350], ...
        'Name', sprintf('%s eye distributions', S(s).id));
    plotHist(subplot(1,3,1), edgesIv,  hIv,  [0.2 0.4 0.75], ...
        sprintf('%s — saccade interval', S(s).id), 'interval (ms)', numel(S(s).interval));
    plotHist(subplot(1,3,2), edgesAmp, hAmp, [0.75 0.35 0.2], ...
        sprintf('%s — saccade amplitude', S(s).id), ['amplitude (' ampUnit ')'], numel(S(s).amplitude));
    plotHist(subplot(1,3,3), edgesDur, hDur, [0.25 0.6 0.35], ...
        sprintf('%s — fixation duration', S(s).id), 'duration (ms)', numel(S(s).duration));
    exportFig(fh, fullfile(outDir, sprintf('%s_eye_hist.png', S(s).id)));
    close(fh);
end

%% Group averages (NY* and H*) ---------------------------------------------
isNY = arrayfun(@(x) startsWith(upper(x.id),'NY'), S);
isH  = arrayfun(@(x) startsWith(upper(x.id),'H'),  S);
groupFigure(S(isNY), 'NY', edgesIv, edgesAmp, edgesDur, ampUnit, outDir);
groupFigure(S(isH),  'H',  edgesIv, edgesAmp, edgesDur, ampUnit, outDir);

%% Save data ----------------------------------------------------------------
save(fullfile(outDir,'eye_event_histograms.mat'), 'S', ...
    'edgesIv','edgesAmp','edgesDur','ampUnit');
fprintf('Done. Figures + data in %s\n', outDir);

%% ======================= local functions ================================
function edges = makeEdges(v, range, nBins, binWidth)
v = v(isfinite(v));
if ~isempty(range)
    lo = range(1); hi = range(2);
else                                % robust auto-range: 0 (or min) to 99th pct
    lo = min(0, prctile(v,0.5)); hi = prctile(v, 99);
end
if hi <= lo, hi = lo + 1; end
if nargin >= 4 && ~isempty(binWidth)
    edges = lo:binWidth:hi;                 % fixed width (frame-aligned)
    if edges(end) < hi, edges(end+1) = edges(end) + binWidth; end
else
    edges = linspace(lo, hi, nBins+1);      % fixed number of bins
end
end

function plotHist(ax, edges, h, col, ttl, xl, n)
ctr = (edges(1:end-1)+edges(2:end))/2;
bar(ax, ctr, h, 1, 'FaceColor', col, 'EdgeColor','none'); 
xlim(ax,[edges(1) edges(end)]);
xlabel(ax, xl); ylabel(ax,'probability');
title(ax, sprintf('%s (n=%d)', ttl, n), 'Interpreter','none');
box(ax,'off');
end

function groupFigure(grp, name, edgesIv, edgesAmp, edgesDur, ampUnit, outDir)
if isempty(grp)
    fprintf('Group %s: no subjects, skipping.\n', name); return;
end
fprintf('Group %s: %d subjects.\n', name, numel(grp));
fh = figure('Color','w','Position',[80 80 1300 350], ...
    'Name', sprintf('%s group eye distributions', name));
groupPanel(subplot(1,3,1), edgesIv,  vertcat(grp.hIv),  [0.2 0.4 0.75], ...
    sprintf('%s group — saccade interval', name), 'interval (ms)', numel(grp));
groupPanel(subplot(1,3,2), edgesAmp, vertcat(grp.hAmp), [0.75 0.35 0.2], ...
    sprintf('%s group — saccade amplitude', name), ['amplitude (' ampUnit ')'], numel(grp));
groupPanel(subplot(1,3,3), edgesDur, vertcat(grp.hDur), [0.25 0.6 0.35], ...
    sprintf('%s group — fixation duration', name), 'duration (ms)', numel(grp));
exportFig(fh, fullfile(outDir, sprintf('group_%s_eye_hist.png', name)));
close(fh);
end

function groupPanel(ax, edges, H, col, ttl, xl, nSubj)
% H: subjects x bins (each row a per-subject probability histogram)
ctr = (edges(1:end-1)+edges(2:end))/2;
m = mean(H,1); sem = std(H,0,1)/sqrt(size(H,1));
hold(ax,'on');
bar(ax, ctr, m, 1, 'FaceColor', col, 'EdgeColor','none', 'FaceAlpha',0.7);
errorbar(ax, ctr, m, sem, 'k', 'linestyle','none', 'CapSize',0, 'LineWidth',0.5);
xlim(ax,[edges(1) edges(end)]);
xlabel(ax, xl); ylabel(ax,'probability');
title(ax, sprintf('%s (mean±SEM, %d subj)', ttl, nSubj), 'Interpreter','none');
box(ax,'off');
end

function exportFig(fh, png)
try, exportgraphics(fh, png, 'Resolution',150); catch, print(fh, png, '-dpng'); end
end