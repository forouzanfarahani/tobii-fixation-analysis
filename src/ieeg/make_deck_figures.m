function make_deck_figures(matFile, outDir)
%MAKE_DECK_FIGURES  Export slide-ready PNGs for the NY961 discussion deck.
%
%   make_deck_figures(matFile, outDir)
%
%   matFile : path to a saved *_ica_compare.mat produced by
%             compare_reref_ica_theta_pooled.m. Must contain R, chanList, tt,
%             thetaBand, nSacTotal, and (for TFR slides) the Tfr struct.
%   outDir  : folder to write PNGs into. Defaults to the .mat's folder /deck_figs.
%
%   Produces, at the filenames the PowerPoint placeholders expect:
%     deck_tfr_B3.png       deck_tfr_D3.png     deck_tfr_D2.png
%     deck_tfr_Ep2.png      (E'2 entorhinal control)
%     deck_waveform_B3.png  (broadband + theta-filtered saccade average)
%     deck_itpc_D.png       (D-shank ITPC, D2 and D3 highlighted)
%
%   These are re-rendered from arrays ALREADY in the .mat -- nothing is
%   recomputed, so this is fast and matches the pipeline's numbers exactly.
%
%   NOTE on the cycles-sweep slide (slide 6): the multi-cycle TFR PNGs
%   (..._tfr_D3_cyc3/5/7.png) are written directly by the main pipeline during
%   the run and are already on disk in its outDir. Drop those three into the
%   sweep placeholder as-is; this script does not regenerate them because the
%   .mat stores only the single canonical-cycles TFR per channel.

if nargin < 1 || isempty(matFile)
    error('Give the path to a *_ica_compare.mat file.');
end
S = load(matFile);
if nargin < 2 || isempty(outDir)
    outDir = fullfile(fileparts(matFile), 'deck_figs');
end
if ~exist(outDir,'dir'), mkdir(outDir); end

req = {'R','chanList','tt'};
for k = 1:numel(req)
    assert(isfield(S, req{k}), 'mat file is missing "%s".', req{k});
end
R        = S.R;
chanList = S.chanList;
tt       = S.tt;
thetaBand = getfield_default(S, 'thetaBand', [4 8]);
N        = getfield_default(S, 'nSacTotal', NaN);

% ITPC reference lines for the given N (Rayleigh)
if ~isnan(N)
    itpcFloor = sqrt(pi)/2/sqrt(N);
    itpc05    = sqrt(5.991/(2*N));
    itpc01    = sqrt(9.210/(2*N));
else
    itpcFloor = NaN; itpc05 = NaN; itpc01 = NaN;
end

% ------------------------------------------------------------------ TFR slides
% Re-render the stored 2x2 (power/ITPC x CMR/BIP) map for the deck's key channels.
if isfield(S,'Tfr') && isfield(S.Tfr,'channels')
    Tfr = S.Tfr;
    wants = {'B3','deck_tfr_B3'; 'D3','deck_tfr_D3'; 'D2','deck_tfr_D2'; ...
             'B''2','deck_tfr_Bp2'; 'E''2','deck_tfr_Ep2'};
    for w = 1:size(wants,1)
        ci = find(strcmp(Tfr.channels, wants{w,1}), 1);
        if isempty(ci), continue; end
        renderTFR(Tfr, ci, itpcFloor, itpc05, thetaBand, ...
            sprintf('%s  (%d cyc, N=%d)', wants{w,1}, ...
                getfield_default(Tfr,'numCycles',NaN), N), ...
            fullfile(outDir, [wants{w,2} '.png']));
    end
else
    warning('No Tfr struct in the .mat -- skipping TFR slide figures.');
end

% ------------------------------------------------------------- waveform slide
% Broadband (grey) + theta-filtered (black) saccade-locked average for B3.
% Uses POOL sums if present; otherwise skips (older .mat may not carry them).
if isfield(S,'POOL') && isfield(S.POOL,'bbSum')
    kc = find(strcmp(chanList,'B3'),1);
    if ~isempty(kc) && S.POOL.wvN(kc) > 0
        fh = figure('Color','w','Position',[80 80 900 520]);
        ax = axes(fh);
        yyaxis(ax,'left');
        plot(ax, tt, S.POOL.bbSum{kc}/S.POOL.wvN(kc), 'Color',[0.6 0.6 0.6],'LineWidth',1.1);
        ylabel(ax,'broadband (\muV)'); ax.YAxis(1).Color=[0.55 0.55 0.55];
        yyaxis(ax,'right');
        plot(ax, tt, S.POOL.thSum{kc}/S.POOL.wvN(kc), 'k','LineWidth',1.8);
        ylabel(ax,'\theta 4-8 Hz (\muV)'); ax.YAxis(2).Color='k';
        xline(ax,0,':'); grid(ax,'on'); ax.FontSize=12;
        xlabel(ax,'time from saccade onset (s)');
        title(ax, sprintf('B3 saccade-locked average (N=%d): spike at t=0, theta after', N));
        exportPNG(fh, fullfile(outDir,'deck_waveform_B3.png'));
    end
end

% ------------------------------------------------------------- D-shank ITPC slide
% D2 and D3 theta ITPC traces, all methods, with reference lines.
renderShankITPC(R, chanList, tt, {'D2','D3'}, itpcFloor, itpc05, itpc01, ...
    'D-shank (parahippocampal) theta ITPC', ...
    fullfile(outDir,'deck_itpc_D.png'));

fprintf('Deck figures written to %s\n', outDir);
end

% ========================================================================
function renderTFR(Tfr, ci, itpcFloor, itpc05, thetaBand, ttlStr, pngPath)
% 2 rows (power, ITPC) x 2 cols (CMR, BIP), matching the pipeline's TFR layout.
f = Tfr.freqs; t = Tfr.t;
haveCMRp  = ~isempty(Tfr.CMR.pow{ci});
haveBIPp  = ~isempty(Tfr.BIP.pow{ci});
haveCMRi  = ~isempty(Tfr.CMR.itpc{ci});
haveBIPi  = ~isempty(Tfr.BIP.itpc{ci});

fh = figure('Color','w','Position',[80 80 1250 900]);
tl = tiledlayout(fh,2,2,'Padding','compact','TileSpacing','compact');

% shared power color scale
pmax = 0;
if haveCMRp, pmax = max(pmax, max(abs(Tfr.CMR.pow{ci}(:)))); end
if haveBIPp, pmax = max(pmax, max(abs(Tfr.BIP.pow{ci}(:)))); end
if pmax==0, pmax = 1; end
% shared ITPC color scale
imax = 0;
if haveCMRi, imax = max(imax, max(Tfr.CMR.itpc{ci}(:))); end
if haveBIPi, imax = max(imax, max(Tfr.BIP.itpc{ci}(:))); end
if imax==0, imax = 0.1; end

ax1 = nexttile(tl); powPanel(ax1,  t,f, val(Tfr.CMR.pow,ci),  pmax, thetaBand, 'CMR power');
ax2 = nexttile(tl); powPanel(ax2,  t,f, val(Tfr.BIP.pow,ci),  pmax, thetaBand, 'BIP power');
ax3 = nexttile(tl); itpcPanel(ax3, t,f, val(Tfr.CMR.itpc,ci), imax, thetaBand, 'CMR ITPC');
ax4 = nexttile(tl); itpcPanel(ax4, t,f, val(Tfr.BIP.itpc,ci), imax, thetaBand, 'BIP ITPC');

annot = ttlStr;
if ~isnan(itpcFloor)
    annot = sprintf('%s   ITPC floor %.3f, p<.05 %.3f', ttlStr, itpcFloor, itpc05);
end
title(tl, annot, 'FontWeight','bold','Interpreter','none');
exportPNG(fh, pngPath);
end

function powPanel(ax, t, f, M, pmax, tb, ttl)
if isempty(M), title(ax,[ttl ' (missing)']); axis(ax,'off'); return; end
axes(ax); %#ok<LAXES>  make ax current so no-handle graphics calls target it
imagesc(t, f, M); set(ax,'YDir','normal');
colormap(ax, redblue()); setclim([-pmax pmax]); colorbar;
hold(ax,'on'); xline(0,'k:'); yline(tb(1),'--','Color',[.4 .4 .4]); yline(tb(2),'--','Color',[.4 .4 .4]);
ylabel('frequency (Hz)'); xlabel('time (s)'); title(ttl); ax.FontSize=11;
end

function itpcPanel(ax, t, f, M, imax, tb, ttl)
if isempty(M), title(ax,[ttl ' (missing)']); axis(ax,'off'); return; end
axes(ax); %#ok<LAXES>
imagesc(t, f, M); set(ax,'YDir','normal');
colormap(ax, hot); setclim([0 imax]); colorbar;
hold(ax,'on'); xline(0,'k:'); yline(tb(1),'--','Color',[.6 .6 .6]); yline(tb(2),'--','Color',[.6 .6 .6]);
ylabel('frequency (Hz)'); xlabel('time (s)'); title(ttl); ax.FontSize=11;
end

% ========================================================================
function renderShankITPC(R, chanList, tt, contacts, fl, p05, p01, ttlStr, pngPath)
cols = struct('CMR',[0.20 0.55 0.25],'WMREF',[0.15 0.35 0.75], ...
              'ICA',[0.80 0.25 0.20],'ICAHP',[1.0 0.5 0.1],'BIP',[0.45 0.20 0.60]);
methods = intersect({'CMR','WMREF','ICA','ICAHP','BIP'}, fieldnames(R)','stable');
n = numel(contacts);
fh = figure('Color','w','Position',[80 80 560*n 460]);
tl = tiledlayout(fh,1,n,'Padding','compact','TileSpacing','compact');
for i = 1:n
    kc = find(strcmp(chanList, contacts{i}),1);
    ax = nexttile(tl); hold(ax,'on');
    if isempty(kc)
        title(ax,[contacts{i} ' (missing)']); axis(ax,'off'); continue;
    end
    for m = 1:numel(methods)
        nm = methods{m};
        if ~isfield(R,nm) || numel(R.(nm).itpc) < kc, continue; end
        y = R.(nm).itpc{kc};
        if all(isnan(y)), continue; end
        plot(ax, tt, y, 'Color', cols.(nm), 'LineWidth',1.5);
    end
    if ~isnan(fl)
        yline(ax, fl,  ':',  'Color',[.5 .5 .5]);
        yline(ax, p05, '--', 'Color',[.5 .5 .5]);
        yline(ax, p01, '-',  'Color',[.5 .5 .5]);
    end
    xline(ax,0,'k:'); grid(ax,'on'); ax.FontSize=12;
    title(ax, contacts{i},'Interpreter','none');
    xlabel(ax,'time from saccade onset (s)');
    if i==1
        ylabel(ax,'theta ITPC');
        legend(ax, methods, 'Location','northwest','Box','off','FontSize',9);
    end
end
title(tl, ttlStr, 'FontWeight','bold','Interpreter','none');
exportPNG(fh, pngPath);
end

% ========================================================================
function v = val(c, i), if i<=numel(c), v=c{i}; else, v=[]; end, end

function out = getfield_default(S, name, def)
if isfield(S,name) && ~isempty(S.(name)), out = S.(name); else, out = def; end
end

function exportPNG(fh, pngPath)
try
    exportgraphics(fh, pngPath, 'Resolution', 200);   % R2020a+
catch
    print(fh, pngPath, '-dpng', '-r200');             % fallback
end
close(fh);
fprintf('  wrote %s\n', pngPath);
end

function cm = redblue()
% simple blue-white-red diverging colormap (no toolbox dependency)
n = 256; h = linspace(-1,1,n)';
r = min(1, 1 + h); r(h>0) = 1;
b = min(1, 1 - h); b(h<0) = 1;
g = 1 - abs(h);
cm = [r g b];
end

function setclim(lims)
% Version-safe color-axis limits on the CURRENT axes: clim (R2022a+) with
% caxis fallback (older). No-handle form avoids builds that reject the
% two-argument handle form of clim on tiledlayout axes.
try
    clim(lims);
catch
    caxis(lims); %#ok<CAXIS>
end
end
