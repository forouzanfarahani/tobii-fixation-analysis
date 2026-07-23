function replot_unfold(matPath, outDir)
%REPLOT_UNFOLD  Redraw rERP + TFR figures from a saved *_unfold_compare.mat.
%
%   replot_unfold(matPath, outDir)
%
%   Lets you regenerate figures from the saved compute WITHOUT rerunning the
%   ~10 min GLM+TFR. Reads R / Tfr / Rerp / tt / tfrChannels from the .mat.
%   The rERP plot is LENGTH-SAFE: it trims the time vector and each channel's
%   rERP to their common length, so a 1-sample mismatch between Unfold's
%   times grid and its beta time dimension cannot crash plotting.
%
%   matPath : full path to *_unfold_compare.mat
%   outDir  : where PNGs go (defaults to the .mat's own folder)

S = load(matPath);
if nargin < 2 || isempty(outDir), outDir = fileparts(matPath); end

R          = S.R;
Tfr        = S.Tfr;
Rerp       = S.Rerp;
tt         = S.tt(:)';
freqs      = Tfr.freqs(:)';
thetaBand  = S.thetaBand;
tfrChannels= S.tfrChannels;
chanList   = Rerp.channels;
rerpT      = Rerp.t(:)';
nSac       = S.nSacTotal;
methods    = intersect({'CMR','BIP','WM'}, fieldnames(Rerp), 'stable');  % auto: 2- or 3-reference files

% infer sub/pool tag from filename for titles/output names
[~, stem] = fileparts(matPath);
tag = erase(stem, '_unfold_compare');     % e.g. NY961_b2_pooled_w-500to1000

cols = struct('CMR',[0 0.45 0.74], 'BIP',[0.85 0.33 0.10], 'WM',[0.055 0.486 0.525]);

% ---- (a) rERP overlay, length-safe ----
for t = 1:numel(tfrChannels)
    ch = tfrChannels{t};
    kc = find(strcmp(chanList, ch), 1);
    if isempty(kc), continue; end
    fh = figure('Color','w','Position',[100 100 760 560]);
    tl = tiledlayout(fh,2,1,'Padding','compact','TileSpacing','compact');

    axB = nexttile(tl); hold(axB,'on');
    hB = gobjects(1,numel(methods)); drewB = false(1,numel(methods));
    for m = 1:numel(methods)
        nm = methods{m};
        y = reshape(Rerp.(nm){kc}, 1, []);
        if isempty(y) || all(y(:)==0), continue; end
        L = min(numel(rerpT), numel(y));
        hB(m) = plot(axB, rerpT(1:L), y(1:L), 'Color', cols.(nm), 'LineWidth', 1.3);
        drewB(m) = true;
    end
    xline(axB,0,'k:'); box(axB,'on'); ylabel(axB,'deconvolved \muV'); title(axB,'broadband rERP');
    if any(drewB), legend(axB, hB(drewB), methods(drewB), 'Location','best'); end

    axT = nexttile(tl); hold(axT,'on');
    fsRerp = 1/median(diff(rerpT));
    hT = gobjects(1,numel(methods)); drewT = false(1,numel(methods));
    for m = 1:numel(methods)
        nm = methods{m};
        y = reshape(Rerp.(nm){kc}, 1, []);
        if isempty(y) || all(y(:)==0), continue; end
        L = min(numel(rerpT), numel(y));
        yf = thetaFilter(y(1:L), fsRerp, thetaBand);
        hT(m) = plot(axT, rerpT(1:L), yf, 'Color', cols.(nm), 'LineWidth', 1.4);
        drewT(m) = true;
    end
    xline(axT,0,'k:'); yline(axT,0,'-','Color',[.7 .7 .7]); box(axT,'on');
    xlabel(axT,'time from saccade onset (s)');
    ylabel(axT,sprintf('%g-%g Hz filtered \\muV', thetaBand(1), thetaBand(2)));
    title(axT,'theta-filtered rERP (count phase-aligned cycles here)');
    if any(drewT), legend(axT, hT(drewT), methods(drewT), 'Location','best'); end

    title(tl, sprintf('%s - %s deconvolved rERP (N=%d)', tag, ch, nSac), 'Interpreter','none');
    saveFig(fh, fullfile(outDir, sprintf('%s_unfold_rerp_%s.png', tag, safeName(ch))));
    close(fh);
end

% ---- (b) TFR power (parula + diverging) + ITPC per target ----
% Three rows: baseline z-scored power in parula (row 1), the same z-power on
% a symmetric diverging scale so the sign of the deviation is obvious
% (row 2), and ITPC (row 3). Rows 2 and 3 side by side answer whether an
% ITPC blob sits over a genuine power increase.
for t = 1:numel(tfrChannels)
    ch = tfrChannels{t};
    fh = figure('Color','w','Position',[100 100 1100 1050]);
    tl = tiledlayout(fh,3,numel(methods),'Padding','compact','TileSpacing','compact');

    % row 1: baseline z-scored power (as stored by the pipeline), parula
    for m = 1:numel(methods)
        nm = methods{m};
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), Tfr.(nm).pow{t});
        set(ax,'YDir','normal'); axis(ax,'tight'); title(ax, sprintf('%s - %s power (z vs baseline)', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:'); colorbar(ax);
    end

    % row 2: the SAME baseline z-scored power, on a diverging scale with
    % WHITE PINNED AT z=0 (baseline). This answers the "high ITPC over low
    % power?" question: red = above baseline, blue = below, white = at
    % baseline. Put it beside the ITPC row and read directly whether an
    % ITPC blob sits over a genuine power increase (red) or near-baseline
    % power (white/blue).
    % The color range is capped at a robust percentile of the positive
    % values, NOT the absolute max. Without this cap the huge 2-3 Hz
    % induced/next-saccade band (real signal, but NOT phase-locked - it is
    % power-only, see the flat ITPC there) would set the scale and wash the
    % theta-band changes to pale. Capping makes the theta band legible.
    % No log/dB: the stored data is already z-units and can be negative.
    for m = 1:numel(methods)
        nm = methods{m};
        Pz = Tfr.(nm).pow{t};
        Pz(~isfinite(Pz)) = 0;
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), Pz);
        set(ax,'YDir','normal'); axis(ax,'tight');
        title(ax, sprintf('%s - %s power (z, 0=baseline)', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:');
        % robust symmetric range about 0: cap at the 98th percentile of |Pz|
        cmax = pctlSafe(abs(Pz(:)), 98);
        if ~isfinite(cmax) || cmax<=0, cmax = max(abs(Pz(:))); end
        if isfinite(cmax) && cmax>0, setSymClim(ax, cmax); end
        colormap(ax, redblue()); colorbar(ax);
    end

    % row 3: ITPC
    for m = 1:numel(methods)
        nm = methods{m};
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), Tfr.(nm).itpc{t});
        set(ax,'YDir','normal'); axis(ax,'tight'); title(ax, sprintf('%s - %s ITPC', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:'); colorbar(ax);
    end

    title(tl, sprintf('%s - %s  (evoked-overlap-corrected, N=%d)', tag, ch, nSac), 'Interpreter','none');
    saveFig(fh, fullfile(outDir, sprintf('%s_unfold_tfr_%s.png', tag, safeName(ch))));
    close(fh);
end
fprintf('replot done -> %s\n', outDir);
end

function setFreqTicks(ax, freqs, thetaBand)
% Frequency ticks that adapt to whatever floor/ceiling the .mat was made
% with. A fixed tick list breaks when a requested tick sits outside the
% actual freqs range: 'extrap' clamps it to the edge index, producing a
% repeated (non-increasing) YTick vector, which set() rejects.
% Fix: keep only ticks inside the range, then drop duplicate indices.
cand = [1 2 4 8 15 20];
cand = cand(cand >= min(freqs) & cand <= max(freqs));
if isempty(cand)
    ylabel(ax,'frequency (Hz)'); xlabel(ax,'time from saccade onset (s)'); return;
end
yl = interp1(freqs, 1:numel(freqs), cand, 'nearest', 'extrap');
[yl, keep] = unique(yl, 'stable');          % collapse ticks landing on one bin
cand = cand(keep);
[yl, ord] = sort(yl);                        % set() requires increasing values
cand = cand(ord);
lbl = arrayfun(@(v) num2str(v), cand, 'UniformOutput', false);
set(ax, 'YTick', yl, 'YTickLabel', lbl);
ylabel(ax,'frequency (Hz)');
for b = thetaBand
    yb = interp1(freqs, 1:numel(freqs), b, 'nearest','extrap');
    yline(ax, yb, '--', 'Color',[.4 .4 .4]);
end
xlabel(ax,'time from saccade onset (s)');
end

function s = safeName(ch), s = strrep(ch,'''','_'); end
function saveFig(fh,png)
try, exportgraphics(fh,png,'Resolution',150); catch, print(fh,png,'-dpng'); end
end

function setSymClim(ax, cmax)
% Version-safe symmetric color axis. clim() on R2022a+, caxis() earlier.
try
    clim(ax, [-cmax cmax]);
catch
    try, caxis(ax, [-cmax cmax]); catch, end %#ok<CTCH>
end
end

function p = pctlSafe(x, q)
% Percentile without the Statistics Toolbox. q in [0,100].
x = sort(x(isfinite(x)));
if isempty(x), p = NaN; return; end
if isscalar(x), p = x; return; end
r = (q/100) * (numel(x)-1) + 1;   % 1-based rank, linear interpolation
lo = floor(r); hi = ceil(r); f = r - lo;
p = x(lo)*(1-f) + x(hi)*f;
end

function cmap = redblue(n)
% Self-contained diverging blue-white-red colormap (no toolbox needed).
% Blue = power below baseline, white = at baseline, red = above baseline.
if nargin < 1 || isempty(n), n = 256; end
n = max(2, round(n));
half = floor(n/2);
top  = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1)];       % blue->white
bot  = [ones(n-half,1), linspace(1,0,n-half)', linspace(1,0,n-half)']; % white->red
cmap = [top; bot];
end

function yf = thetaFilter(y, fs, band)
% Zero-phase band-pass for the theta-filtered rERP trace (toolbox-optional).
y = y(:)';
ord = round(3 * fs / band(1));
ord = min(ord, floor((numel(y)-1)/3));
ord = max(ord, 4);
try
    b = fir1(ord, band/(fs/2), 'bandpass');
    yf = filtfilt(b, 1, y);
catch
    n  = -ord:ord;
    lp = @(fc) sinc(2*fc/fs .* n) .* (2*fc/fs);
    h  = (lp(band(2)) - lp(band(1)));
    h  = h .* hamming(numel(n))';
    h  = h - mean(h);
    yf = filtfiltManual(h, y);
end
end

function y2 = filtfiltManual(h, x)
pad = numel(h);
xp  = [fliplr(x(1:min(pad,end))), x, fliplr(x(max(1,end-pad+1):end))];
f1  = conv(xp, h, 'same');
f2  = conv(fliplr(f1), h, 'same');
y2  = fliplr(f2);
y2  = y2(pad+1 : pad+numel(x));
end
