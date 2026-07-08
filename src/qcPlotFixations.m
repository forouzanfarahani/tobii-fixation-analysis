function fig = qcPlotFixations(ct, clean, fs, tobii_ts, savePath, titleStr, screenW, screenH)
%QCPLOTFIXATIONS  Quality-control overlay for one movie's fixation/saccade run.
%
%   fig = qcPlotFixations(ct, clean, fs, tobii_ts, savePath, titleStr, screenW, screenH)
%
%   Top panel : x(t) and y(t) with fixations (green), saccades (red) and
%               blink/interpolated regions (grey) shaded. Time is in seconds
%               relative to movie onset (t=0 at tobii_ts(1)); the pre-stimulus
%               crop appears as negative time.
%   Bottom    : spatial scanpath -- gaze trace with fixations as circles sized
%               by duration and numbered in temporal order. The screen box is
%               drawn and the axis pinned to [0 screenW] x [0 screenH] (16:9,
%               so no 'axis equal'); out-of-bounds fixations sit outside the box.
%
%   INPUTS
%     ct       : cleanTable from preprocessForClusterFix (x_proc, y_proc,
%                blink, timestamp).
%     clean    : struct from cleanEventsByBlink (fixationtimes, fixations,
%                saccadetimes, fixation_split).
%     fs       : sampling rate in Hz.
%     tobii_ts : movie-frame timestamps (us); tobii_ts(1) defines t=0.
%     savePath : (optional) path to save a PNG. '' or omitted -> no save.
%     titleStr : (optional) figure title (e.g. subject/block/movie).
%     screenW  : (optional) screen width  in px (default 1920).
%     screenH  : (optional) screen height in px (default 1080).

if nargin < 5, savePath = ''; end
if nargin < 6, titleStr = ''; end
if nargin < 7 || isempty(screenW), screenW = 1920; end
if nargin < 8 || isempty(screenH), screenH = 1080; end

t   = (double(ct.timestamp) - tobii_ts(1)) / 1e6;   % seconds, 0 = movie onset
x   = ct.x_proc;
y   = ct.y_proc;
blk = logical(ct.blink);
N   = numel(t);

fig = figure('Color','w','Position',[100 100 1100 750]);

% ===== Top: time series with event shading ================================
ax1 = subplot(3,1,[1 2]); hold(ax1,'on');
yl = [min([x;y],[],'omitnan') max([x;y],[],'omitnan')];
if ~all(isfinite(yl)), yl = [0 1]; end
pad = 0.05*range(yl); yl = [yl(1)-pad yl(2)+pad];

    function shade(idxPairs, col, alpha)
        for k = 1:size(idxPairs,2)
            a = max(1,idxPairs(1,k)); b = min(N,idxPairs(2,k));
            if a > b, continue; end
            patch(ax1, t([a b b a]), [yl(1) yl(1) yl(2) yl(2)], col, ...
                'FaceAlpha',alpha,'EdgeColor','none','HandleVisibility','off');
        end
    end

% blink spans (from contiguous runs of blk)
dd = diff([false; blk(:); false]);
bS = find(dd==1); bE = find(dd==-1)-1;
shade([bS.'; bE.'], [0.6 0.6 0.6], 0.35);

% fixation & saccade spans
if ~isempty(clean.fixationtimes), shade(clean.fixationtimes, [0.2 0.7 0.2], 0.20); end
if ~isempty(clean.saccadetimes), shade(clean.saccadetimes, [0.85 0.2 0.2], 0.20); end

hx = plot(ax1, t, x, 'Color',[0 0.2 0.7], 'LineWidth',1);
hy = plot(ax1, t, y, 'Color',[0.7 0.35 0], 'LineWidth',1);
xline(ax1, 0, 'k--', 'movie onset', 'HandleVisibility','off', ...
    'LabelVerticalAlignment','bottom');
ylim(ax1, yl);
xlabel(ax1,'time from movie onset (s)');
ylabel(ax1,'gaze position');
legend([hx hy], {'x','y'}, 'Location','northeast');
title(ax1, titleStr, 'Interpreter','none');
grid(ax1,'on'); hold(ax1,'off');

% ===== Bottom: spatial scanpath ===========================================
ax2 = subplot(3,1,3); hold(ax2,'on');
plot(ax2, x, y, 'Color',[0.8 0.8 0.85], 'LineWidth',0.5);   % raw path
F = size(clean.fixationtimes,2);
if F > 0
    fixdur_ms = (clean.fixationtimes(2,:)-clean.fixationtimes(1,:)+1)/fs*1000;
    sz = 20 + 3*sqrt(max(fixdur_ms,1));                     % size ~ duration
    fx = clean.fixations(1,:); fy = clean.fixations(2,:);
    plot(ax2, fx, fy, '-', 'Color',[0.5 0.5 0.6]);         % scanpath order
    scatter(ax2, fx, fy, sz, 1:F, 'filled', ...
        'MarkerEdgeColor','k','MarkerFaceAlpha',0.75);
    for i = 1:F
        text(ax2, fx(i), fy(i), sprintf(' %d',i), 'FontSize',7);
    end
    cb = colorbar(ax2); cb.Label.String = 'fixation order';
    colormap(ax2, parula);
end
% Draw the screen rectangle and pin the axis to it (16:9, not square, so no
% 'axis equal'). Points outside the box would be visibly out of bounds.
rectangle(ax2, 'Position',[0 0 screenW screenH], ...
    'EdgeColor',[0.3 0.3 0.3], 'LineStyle','--');
axis(ax2,'ij');                 % screen coords: y down
xlim(ax2, [0 screenW]); ylim(ax2, [0 screenH]);
xlabel(ax2,'x'); ylabel(ax2,'y');
title(ax2, sprintf('%d fixations (circle size ~ duration)', F));
grid(ax2,'on'); hold(ax2,'off');

% ===== Save ===============================================================
if ~isempty(savePath)
    try
        exportgraphics(fig, savePath, 'Resolution',150);
    catch
        print(fig, savePath, '-dpng', '-r150');   % older MATLAB fallback
    end
end

end
