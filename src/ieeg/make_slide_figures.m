%% Presentation-ready figures from a saved comparison .mat
%
%  Re-plots your EXISTING results (from compare_reref_ica_theta[_pooled].m) as
%  clean, large, single-panel figures sized for slides -- instead of the dense
%  14-panel per-shank grids. Nothing is recomputed except the local-vs-common
%  bootstrap (its samples aren't saved); all power/ITPC come straight from the
%  saved R struct, so these match what you already interpreted.
%
%  INPUT : a *_ica_compare.mat saved by either pipeline. It contains:
%          R (per-channel .pow/.itpc for CMR/WMREF/ICA/BIP), chanList, tt,
%          thetaBand, icaInfo, and (pooled only) nSacTotal.
%          If the .mat also has a Tfr struct (added by the pooled pipeline's
%          TFR save block, see snippet at the bottom of this comment), the
%          script produces slide TFR panels too.
%  OUTPUT: PNGs at slide resolution in outDir.
%
%  Figures produced:
%    1) ITPC, one representative channel                     -> _slide_itpc_<chan>.png
%    2) Power, one representative channel                    -> _slide_power_<chan>.png
%    3) ITPC, shank-averaged (mean +/- SEM over contacts)    -> _slide_itpc_shankavg.png
%    4) Power, shank-averaged                                -> _slide_power_shankavg.png
%    5) Local-vs-common bootstrap (recomputed)               -> _slide_localcommon.png
%    6) TFR, one panel per (channel x method x measure)      -> _slide_tfr_<pow|itpc>_<method>_<chan>.png
%
%  SNIPPET to add to compare_reref_ica_theta_pooled.m (just before the final
%  save() call), so the .mat carries TFR arrays for this script to render.
%  Adjust the source variable names to match your pooled-pipeline names.
%
%     Tfr = struct();
%     Tfr.freqs     = tfrFreqs;      % 1 x nFreq (log-spaced Hz)
%     Tfr.t         = tfrT;          % 1 x nTime (s from saccade)
%     Tfr.channels  = tfrChannels;   % cell array of names, e.g. {'B3','B2','B''2'}
%     Tfr.numCycles = tfrNumCycles;
%     Tfr.CMR.pow   = tfrCMRPow;     % 1 x nChan cell, each nFreq x nTime, z vs baseline
%     Tfr.CMR.itpc  = tfrCMRItpc;    % 1 x nChan cell, each nFreq x nTime, [0..1]
%     Tfr.BIP.pow   = tfrBIPPow;
%     Tfr.BIP.itpc  = tfrBIPItpc;
%     save(outMat, 'R','chanList','tt','thetaBand','nSacTotal','icaInfo','Tfr','-v7.3');
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
matFile   = 'D:\Data\eyetracking_data\ica_compare\NY961_b2_pooled_ica_compare.mat'; % <-- your saved .mat
outDir    = 'D:\Data\eyetracking_data\slide_figs';

% Representative single channel. For NY961, anterior hippocampus = B2,B3,B4
% (100% Right-Hippocampus per anatomy). B3 is the safe middle pick.
% NOTE: A9 is 100% white matter -- do NOT use it as a hippocampal example.
chanToShow  = 'B''2';                       % left ant. hippocampus, middle contact
avgContacts = {'B''1','B''2','B''3'};       % left hippocampus (all 100% Left-Hippocampus)
avgLabel    = 'B'' (left hippocampus)';

methodsToPlot = {'CMR','WMREF','ICA','BIP'};   % subset/order of methods to draw
localWin  = [0.05 0.45]; % post-saccade window for the bootstrap (match your run)
fontSz    = 20;          % base font size for slides
lineW     = 2.5;         % line width

% ---- TFR slide panels (needs a Tfr struct in the .mat, see header snippet) ----
plotTFR      = true;
tfrChanShow  = {chanToShow};                    % channels to render TFR for; add more if wanted
tfrMethods   = {'CMR','BIP'};                   % which references to render as separate PNGs
tfrThetaBand = [4 8];                           % dashed reference lines on the TFR
tfrFreqTicks = [2 4 6 8 10 15 20 30];           % y-axis label ticks (log placement)

if ~exist(outDir,'dir'), mkdir(outDir); end

% slide-friendly colours (match the pipeline)
cols = struct('CMR',[0.20 0.50 0.20], 'WMREF',[0.20 0.40 0.80], ...
              'ICA',[0.85 0.30 0.20], 'BIP',[0.50 0.20 0.60]);

%% Load ---------------------------------------------------------------------
S = load(matFile);
assert(isfield(S,'R') && isfield(S,'tt') && isfield(S,'chanList'), ...
    'This .mat does not look like a comparison output (needs R, tt, chanList).');
R = S.R; tt = S.tt; chanList = S.chanList;
if isfield(S,'nSacTotal'), Nsac = S.nSacTotal; else, Nsac = NaN; end
[~, matStem] = fileparts(matFile);
tag = @(name) fullfile(outDir, sprintf('%s_slide_%s.png', matStem, name));

% only keep methods that actually exist in R
methodsToPlot = methodsToPlot(cellfun(@(m) isfield(R,m), methodsToPlot));

%% 1-2) Single representative channel: ITPC and power ----------------------
kc = find(strcmp(chanList, chanToShow), 1);
if isempty(kc)
    warning('Channel %s not found; using first channel %s instead.', chanToShow, chanList{1});
    kc = 1; chanToShow = chanList{1};
end
singlePanel('itpc',  R, tt, kc, chanToShow, methodsToPlot, cols, fontSz, lineW, Nsac, ...
    'theta ITPC', tag(['itpc_' slug(chanToShow)]));
singlePanel('pow',   R, tt, kc, chanToShow, methodsToPlot, cols, fontSz, lineW, Nsac, ...
    'theta power (z vs baseline)', tag(['power_' slug(chanToShow)]));

%% 3-4) Shank-averaged: ITPC and power (mean +/- SEM over contacts) ---------
if exist('avgContacts','var') && ~isempty(avgContacts)
    % average an explicit set of contacts (e.g. only the hippocampal ones)
    ck = find(ismember(chanList, avgContacts));
    missing = setdiff(avgContacts, chanList);
    if ~isempty(missing)
        warning('avgContacts not found and skipped: %s', strjoin(missing, ', '));
    end
    avgName = avgLabel;
else
    % fall back to the whole base shank
    ck = shankContacts(chanList, shankAvg);
    avgName = ['shank ' shankAvg];
end
if isempty(ck)
    warning('No contacts to average; skipping shank-averaged figures.');
else
    shankPanel('itpc', R, tt, ck, avgName, methodsToPlot, cols, fontSz, lineW, Nsac, ...
        'theta ITPC', tag('itpc_shankavg'));
    shankPanel('pow',  R, tt, ck, avgName, methodsToPlot, cols, fontSz, lineW, Nsac, ...
        'theta power (z vs baseline)', tag('power_shankavg'));
end

%% 5) Local-vs-common bootstrap (recomputed from R) ------------------------
if isfield(R,'BIP')
    bootstrapPanel(R, tt, chanList, localWin, fontSz, tag('localcommon'), Nsac);
else
    fprintf('No BIP in R -- skipping bootstrap figure.\n');
end

%% 6) TFR slide panels ------------------------------------------------------
if plotTFR
    if ~isfield(S,'Tfr')
        fprintf(['[TFR] No Tfr struct in %s\n' ...
                 '      -> skipping TFR slide figures.\n' ...
                 '      Add the TFR save block to compare_reref_ica_theta_pooled.m ' ...
                 '(see the header of this file) and re-run the pooled pipeline.\n'], ...
                 matFile);
    else
        Tfr = S.Tfr;
        assert(isfield(Tfr,'freqs') && isfield(Tfr,'t') && isfield(Tfr,'channels'), ...
            'Tfr is missing required fields (needs freqs, t, channels).');
        for c = 1:numel(tfrChanShow)
            chName = tfrChanShow{c};
            kt = find(strcmp(Tfr.channels, chName), 1);
            if isempty(kt)
                warning('TFR channel %s not present in Tfr.channels (%s); skipping.', ...
                    chName, strjoin(Tfr.channels, ', '));
                continue;
            end
            for m = 1:numel(tfrMethods)
                mm = tfrMethods{m};
                if ~isfield(Tfr, mm)
                    warning('Method %s not in Tfr; skipping.', mm);
                    continue;
                end
                % power panel
                if isfield(Tfr.(mm),'pow') && numel(Tfr.(mm).pow) >= kt ...
                        && ~isempty(Tfr.(mm).pow{kt})
                    tfrSlidePanel(Tfr.(mm).pow{kt}, Tfr.freqs, Tfr.t, 'pow', ...
                        mm, chName, fontSz, tfrThetaBand, tfrFreqTicks, ...
                        tag(sprintf('tfr_pow_%s_%s',  mm, slug(chName))), Nsac);
                end
                % ITPC panel
                if isfield(Tfr.(mm),'itpc') && numel(Tfr.(mm).itpc) >= kt ...
                        && ~isempty(Tfr.(mm).itpc{kt})
                    tfrSlidePanel(Tfr.(mm).itpc{kt}, Tfr.freqs, Tfr.t, 'itpc', ...
                        mm, chName, fontSz, tfrThetaBand, tfrFreqTicks, ...
                        tag(sprintf('tfr_itpc_%s_%s', mm, slug(chName))), Nsac);
                end
            end
        end
    end
end

fprintf('Done. Slide figures written to %s\n', outDir);

%% ======================= local functions ================================
function singlePanel(field, R, tt, kc, chanName, methods, cols, fontSz, lineW, Nsac, ylab, outPng)
% one large panel, one channel, all methods
fh = figure('Color','w','Position',[100 100 1000 620]);
ax = axes(fh); hold(ax,'on');
h = gobjects(1,numel(methods));
for m = 1:numel(methods)
    nm = methods{m}; y = R.(nm).(field){kc};
    h(m) = plot(ax, tt, y, 'Color', cols.(nm), 'LineWidth', lineW);
end
xline(ax, 0, ':', 'Color',[0.4 0.4 0.4], 'LineWidth',1.2);
if strcmp(field,'pow'), yline(ax, 0, ':', 'Color',[0.6 0.6 0.6]); end
grid(ax,'off'); box(ax,'off');
set(ax,'FontName','Arial','FontSize',fontSz,'LineWidth',1.2);
xlabel(ax,'time from saccade onset (s)','FontName','Arial','FontSize',fontSz);
ylabel(ax, ylab,'FontName','Arial','FontSize',fontSz);
ttl = sprintf('%s', chanName);
if ~isnan(Nsac), ttl = sprintf('%s   (N = %d saccades)', chanName, Nsac); end
title(ax, ttl, 'FontName','Arial','FontSize',fontSz+2,'FontWeight','bold');
legend(ax, h, methods, 'Location','northwest','Box','off','FontName','Arial','FontSize',fontSz-2);
xlim(ax, [tt(1) tt(end)]);
exportSlide(fh, outPng);
end

function shankPanel(field, R, tt, ck, shankName, methods, cols, fontSz, lineW, Nsac, ylab, outPng)
% one large panel, mean +/- SEM across the shank's contacts, all methods
fh = figure('Color','w','Position',[100 100 1000 620]);
ax = axes(fh); hold(ax,'on');
h = gobjects(1,numel(methods));
for m = 1:numel(methods)
    nm = methods{m};
    Y = [];
    for j = 1:numel(ck)
        y = R.(nm).(field){ck(j)};
        if all(isnan(y)), continue; end
        Y = [Y; y]; %#ok<AGROW>
    end
    if isempty(Y), continue; end
    mu = mean(Y,1); se = std(Y,0,1)/sqrt(size(Y,1));
    c = cols.(nm);
    fill(ax, [tt fliplr(tt)], [mu+se fliplr(mu-se)], c, ...
        'FaceAlpha',0.15, 'EdgeColor','none');
    h(m) = plot(ax, tt, mu, 'Color', c, 'LineWidth', lineW);
end
xline(ax, 0, ':', 'Color',[0.4 0.4 0.4], 'LineWidth',1.2);
if strcmp(field,'pow'), yline(ax, 0, ':', 'Color',[0.6 0.6 0.6]); end
box(ax,'off'); set(ax,'FontName','Arial','FontSize',fontSz,'LineWidth',1.2);
xlabel(ax,'time from saccade onset (s)','FontName','Arial','FontSize',fontSz);
ylabel(ax, ylab,'FontName','Arial','FontSize',fontSz);
ttl = sprintf('%s (mean \\pm SEM, %d contacts)', shankName, numel(ck));
if ~isnan(Nsac), ttl = sprintf('%s  -  mean \\pm SEM over %d contacts, N = %d saccades', shankName, numel(ck), Nsac); end
title(ax, ttl, 'FontName','Arial','FontSize',fontSz,'FontWeight','bold');
valid = arrayfun(@(g) isgraphics(g), h);
legend(ax, h(valid), methods(valid), 'Location','northwest','Box','off','FontName','Arial','FontSize',fontSz-2);
xlim(ax, [tt(1) tt(end)]);
exportSlide(fh, outPng);
end

function bootstrapPanel(R, tt, chanList, localWin, fontSz, outPng, Nsac)
% recompute the panel-I bootstrap: bipolar minus reference post-saccade power
postMask = tt >= localWin(1) & tt <= localWin(2);
baselines = {'CMR','WMREF'}; baselines = baselines(cellfun(@(m) isfield(R,m), baselines));
fh = figure('Color','w','Position',[100 100 900 520]);
tl = tiledlayout(fh, numel(baselines), 1, 'Padding','compact','TileSpacing','compact');
for bi = 1:numel(baselines)
    refName = baselines{bi};
    d = nan(numel(chanList),1);
    for kc = 1:numel(chanList)
        pb = R.BIP.pow{kc}; pr = R.(refName).pow{kc};
        if all(isnan(pb)) || all(isnan(pr)), continue; end
        d(kc) = mean(pb(postMask)) - mean(pr(postMask));
    end
    d = d(~isnan(d));
    nB = 5000; bm = zeros(nB,1);
    for b = 1:nB, bm(b) = mean(d(randi(numel(d), numel(d), 1))); end
    ci = prctile(bm, [2.5 97.5]); pTwo = 2*min(mean(bm<=0), mean(bm>=0));
    ax = nexttile(tl); histogram(ax, bm, 40, 'FaceColor',[0.5 0.2 0.6],'EdgeColor','none'); hold(ax,'on');
    xline(ax, 0, 'k--', 'LineWidth',1.5);
    xline(ax, mean(bm), 'Color',[0.5 0.2 0.6],'LineWidth',2);
    sig = ''; if ci(1)>0 || ci(2)<0, sig = '  *'; end
    title(ax, sprintf('BIP - %s:  mean %.2f,  95%% CI [%.2f, %.2f],  p = %.3f%s', ...
        refName, mean(bm), ci(1), ci(2), pTwo, sig), 'FontName','Arial','FontSize',fontSz-4);
    set(ax,'FontName','Arial','FontSize',fontSz-6,'LineWidth',1.1); box(ax,'off');
    ylabel(ax,'bootstraps','FontName','Arial','FontSize',fontSz-6);
end
xlabel(tl,'\Delta theta power (bipolar - reference), z','FontName','Arial','FontSize',fontSz-4);
ttl = 'local vs common-mode';
if ~isnan(Nsac), ttl = sprintf('local vs common-mode  (N = %d saccades)', Nsac); end
title(tl, ttl, 'FontName','Arial','FontSize',fontSz-2,'FontWeight','bold');
exportSlide(fh, outPng);
end

function tfrSlidePanel(Z, f, t, field, method, chName, fontSz, thetaBand, freqTicks, outPng, Nsac)
% One large slide-styled TFR panel for a single channel/method/measure.
%   Z         : nFreq x nTime matrix (power z or ITPC).
%   f         : 1 x nFreq (Hz, monotonically increasing, log-spaced OK).
%   t         : 1 x nTime (s from saccade onset).
%   field     : 'pow' (diverging redblue, symmetric CLim) or 'itpc' (hot, [0 max]).
%   method    : label for title, e.g. 'CMR', 'BIP'.
%   thetaBand : 2-vector of Hz values to mark with horizontal dashed lines.
%   freqTicks : Hz values for y-axis ticks (positioned via log-space interp).
if isempty(Z) || all(isnan(Z(:)))
    warning('Empty/NaN TFR for %s %s %s; skipping.', chName, method, field);
    return;
end
f = f(:).';    % row
if size(Z,1) ~= numel(f)
    error('TFR size mismatch: Z is %dx%d but freqs has %d entries.', ...
        size(Z,1), size(Z,2), numel(f));
end

fh = figure('Color','w','Position',[100 100 1000 640]);
ax = axes(fh);
imagesc(ax, t, 1:numel(f), Z);          % y axis in row-index units (for log placement)
set(ax, 'YDir','normal');

% log-spaced y ticks (Hz -> row index via linear interp)
ticks = freqTicks(freqTicks >= min(f) & freqTicks <= max(f));
yt    = interp1(f, 1:numel(f), ticks, 'linear');
set(ax, 'YTick', yt, 'YTickLabel', arrayfun(@(x) sprintf('%g',x), ticks, 'uni', false));

% colormap and CLim
if strcmpi(field,'pow')
    colormap(ax, redblue(256));
    m = max(abs(Z(:))); if m == 0 || isnan(m), m = 1; end
    set(ax, 'CLim', [-m m]);
    cbLabel = 'power (z vs baseline)';
    ttlMeas = 'power';
else
    colormap(ax, hot(256));
    hi = max(Z(:)); if hi == 0 || isnan(hi), hi = 1; end
    set(ax, 'CLim', [0 hi]);
    cbLabel = 'ITPC';
    ttlMeas = 'ITPC';
end
cb = colorbar(ax);
ylabel(cb, cbLabel, 'FontName','Arial','FontSize',fontSz);
set(cb, 'FontName','Arial','FontSize',fontSz-4);

% theta band dashed lines (drawn in row-index units) and t=0
hold(ax,'on');
for fb = thetaBand
    idx = interp1(f, 1:numel(f), fb, 'linear');
    if ~isnan(idx)
        plot(ax, [t(1) t(end)], [idx idx], ':', 'Color',[0.4 0.4 0.4], 'LineWidth',1.2);
    end
end
xline(ax, 0, ':', 'Color',[0.4 0.4 0.4], 'LineWidth',1.2);

set(ax, 'FontName','Arial','FontSize',fontSz,'LineWidth',1.2);
xlabel(ax, 'time from saccade onset (s)', 'FontName','Arial','FontSize',fontSz);
ylabel(ax, 'frequency (Hz)', 'FontName','Arial','FontSize',fontSz);

ttl = sprintf('%s  -  %s  -  %s', chName, method, ttlMeas);
if ~isnan(Nsac), ttl = sprintf('%s   (N = %d saccades)', ttl, Nsac); end
title(ax, ttl, 'FontName','Arial','FontSize',fontSz+2, 'FontWeight','bold');

xlim(ax, [t(1) t(end)]);
exportSlide(fh, outPng);
end

function c = redblue(n)
% diverging blue-white-red colormap (pipeline-compatible)
if nargin < 1, n = 256; end
half = floor(n/2); rest = n - half;
r = [linspace(0.2,1,half), ones(1,rest)];
g = [linspace(0.2,1,half), linspace(1,0.2,rest)];
b = [ones(1,half),         linspace(1,0.2,rest)];
c = [r(:), g(:), b(:)];
end

function ck = shankContacts(chanList, shankName)
% indices of contacts on a base shank (includes the primed shank too? no --
% base only, matching how you view one shank per figure). Set to base match.
ck = [];
for i = 1:numel(chanList)
    tok = regexp(chanList{i}, '^([A-Za-z]+''?)(\d+)$', 'tokens','once');
    if isempty(tok), continue; end
    if strcmp(tok{1}, shankName), ck(end+1) = i; end %#ok<AGROW>
end
end

function s = slug(name), s = regexprep(name, '[^A-Za-z0-9]', 'p'); end

function exportSlide(fh, outPng)
try
    exportgraphics(fh, outPng, 'Resolution', 200);
catch
    print(fh, outPng, '-dpng', '-r200');
end
end
