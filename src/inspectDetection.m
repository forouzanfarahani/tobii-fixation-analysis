function inspectDetection(fixPath, varargin)
%INSPECTDETECTION  Interactive viewer to judge fixation/saccade detection.
%
%   inspectDetection(fixPath)
%   inspectDetection(fixPath, 'WinSec', 5)
%
%   Opens one movie's '<stem>_fix.mat' and shows x(t) and y(t) (screen px)
%   overlaid in a SINGLE axis, with every sample labeled as one of three
%   categories:
%       fixation (green) | saccade (red) | discarded (grey)
%   "discarded" = blink/interpolated samples and any ClusterFix event removed
%   or trimmed by cleanEventsByBlink (i.e. every sample not in a KEPT event).
%
%   NAVIGATION (click the figure first so it has focus)
%     left / right arrow : pan
%     up / down arrow    : zoom in / out (shrink / grow the time window)
%     r                  : reset to the start at the default window
%     f                  : fit whole recording in view
%     click on a span    : print that event's details to the command window
%
%   Time axis is seconds relative to movie onset (t=0 at tobii_ts(1)).

ip = inputParser;
ip.addParameter('WinSec', 5);
ip.parse(varargin{:});
winLen0 = ip.Results.WinSec;

% ---- Load ----------------------------------------------------------------
S = load(fixPath);
ct = S.cleanTable; clean = S.clean;
fs = S.params.SampleRate;
onset = S.tobii_ts(1);

t   = (double(ct.timestamp) - onset)/1e6;   % s from movie onset
x   = ct.x_proc; y = ct.y_proc;
blk = logical(ct.blink);
N   = numel(t);

% ---- Per-sample category: fixation / saccade / discarded -----------------
cat = repmat("discarded", N, 1);
ft = clean.fixationtimes; st = clean.saccadetimes;
for k = 1:size(ft,2), cat(max(1,ft(1,k)):min(N,ft(2,k))) = "fixation"; end
for k = 1:size(st,2), cat(max(1,st(1,k)):min(N,st(2,k))) = "saccade";  end

% contiguous runs of a single category
chg    = [true; cat(2:end) ~= cat(1:end-1)];
rs     = find(chg);
re     = [rs(2:end)-1; N];
rtype  = cat(rs);
% number the fixations in order (for labels)
fixNo  = zeros(numel(rs),1);
c = 0;
for i = 1:numel(rs)
    if rtype(i) == "fixation", c = c + 1; fixNo(i) = c; end
end

% ---- Console summary + quick flags ---------------------------------------
[~, stem] = fileparts(fixPath);
fprintf('\n=== inspectDetection: %s ===\n', stem);
fprintf('  fixations kept: %d | saccades kept: %d | discarded samples: %.1f%%\n', ...
    size(ft,2), size(st,2), 100*mean(cat=="discarded"));
% suspicious: 1-sample saccades, saccades overlapping blink (should be none)
sacLen = st(2,:) - st(1,:) + 1;
nShort = sum(sacLen < 2);
nSacBlink = 0;
for k = 1:size(st,2), if any(blk(st(1,k):st(2,k))), nSacBlink = nSacBlink + 1; end, end
if nShort > 0,    fprintf('  [flag] %d saccade(s) < 2 samples\n', nShort); end
if nSacBlink > 0, fprintf('  [flag] %d kept saccade(s) overlap a blink (unexpected)\n', nSacBlink); end
fprintf('  keys: <- -> pan | up/down zoom | r reset | f fit | click a span for details\n\n');

colFix = [0.2 0.7 0.2]; colSac = [0.85 0.2 0.2]; colDis = [0.6 0.6 0.6];
colX   = [0 0.2 0.7];    colY   = [0.85 0.4 0];

% ---- Figure --------------------------------------------------------------
fig = figure('Color','w','Position',[80 120 1200 500], 'Name', stem, ...
    'NumberTitle','off');
ax = axes(fig);
labelH = [];   % handles to current text labels

drawAll();
title(ax, sprintf('%s   (green=fixation, red=saccade, grey=discarded)', stem), ...
    'Interpreter','none');
xlabel(ax, 'time from movie onset (s)'); ylabel(ax, 'gaze position (px)');

winLen = winLen0; winStart = t(1);
applyView();

set(fig, 'WindowKeyPressFcn', @onKey, 'WindowButtonDownFcn', @onClick);

% ======================= nested functions ================================
    function drawAll()
        cla(ax); hold(ax,'on');
        both = [x; y];
        yl = [min(both,[],'omitnan') max(both,[],'omitnan')];
        if ~all(isfinite(yl)) || yl(1)==yl(2), yl = [0 1]; end
        pad = 0.06*(yl(2)-yl(1)); yl = [yl(1)-pad yl(2)+pad];
        % event shading (behind traces), spanning both x and y range
        for i = 1:numel(rs)
            switch rtype(i)
                case "fixation", col = colFix; a = 0.18;
                case "saccade",  col = colSac; a = 0.20;
                otherwise,       col = colDis; a = 0.35;
            end
            ta = t(rs(i)); tb = t(re(i));
            patch(ax, [ta tb tb ta], [yl(1) yl(1) yl(2) yl(2)], col, ...
                'FaceAlpha', a, 'EdgeColor','none', 'HandleVisibility','off');
        end
        hX = plot(ax, t, x, 'Color', colX, 'LineWidth', 0.75);
        hY = plot(ax, t, y, 'Color', colY, 'LineWidth', 0.75);
        xline(ax, 0, 'k--', 'HandleVisibility','off');
        ylim(ax, yl); grid(ax,'on');
        % proxy patches so the shading colors appear in the legend
        pF = patch(ax, 'XData', NaN, 'YData', NaN, 'FaceColor', colFix, ...
            'FaceAlpha', 0.18, 'EdgeColor', 'none');
        pS = patch(ax, 'XData', NaN, 'YData', NaN, 'FaceColor', colSac, ...
            'FaceAlpha', 0.20, 'EdgeColor', 'none');
        pD = patch(ax, 'XData', NaN, 'YData', NaN, 'FaceColor', colDis, ...
            'FaceAlpha', 0.35, 'EdgeColor', 'none');
        legend([hX hY pF pS pD], ...
            {'x','y','fixation','saccade','discarded'}, ...
            'Location','northeastoutside', 'AutoUpdate','off');
        hold(ax,'off');
        set(ax, 'UserData', yl);
    end

    function applyView()
        winStart = max(t(1), min(winStart, t(end)-winLen));
        xlim(ax, [winStart winStart+winLen]);
        refreshLabels();
    end

    function refreshLabels()
        delete(labelH(ishandle(labelH))); labelH = [];
        xl = xlim(ax); yl = get(ax,'UserData');
        vis = find(t(re) >= xl(1) & t(rs) <= xl(2));
        if numel(vis) > 60, return; end          % too dense -> skip labels
        for i = vis(:)'
            switch rtype(i)
                case "fixation", txt = sprintf('F%d', fixNo(i));
                case "saccade",  txt = 'S';
                otherwise,       txt = 'D';
            end
            tc = (t(rs(i)) + t(re(i)))/2;
            labelH(end+1) = text(ax, tc, yl(2), txt, ...
                'HorizontalAlignment','center', 'VerticalAlignment','top', ...
                'FontSize',8, 'Clipping','on'); %#ok<AGROW>
        end
    end

    function onKey(~, ev)
        switch ev.Key
            case 'rightarrow', winStart = winStart + 0.8*winLen; applyView();
            case 'leftarrow',  winStart = winStart - 0.8*winLen; applyView();
            case 'uparrow',    winLen = max(0.2, winLen*0.6);    applyView();
            case 'downarrow',  winLen = min(t(end)-t(1), winLen/0.6); applyView();
            case 'r', winStart = t(1); winLen = winLen0;         applyView();
            case 'f', winStart = t(1); winLen = t(end)-t(1);     applyView();
        end
    end

    function onClick(~, ~)
        cp = get(ax, 'CurrentPoint'); tc = cp(1,1);
        xl = xlim(ax);
        if tc < xl(1) || tc > xl(2), return; end
        [~, idx] = min(abs(t - tc));
        ri = find(rs <= idx & re >= idx, 1);
        if isempty(ri), return; end
        s = rs(ri); e = re(ri);
        dur = (e - s + 1)/fs*1000;
        fprintf('--- clicked %s  (t = %.3f s) ---\n', rtype(ri), tc);
        fprintf('   samples %d..%d | %.1f ms | onset %.3f s\n', s, e, dur, t(s));
        switch rtype(ri)
            case "fixation"
                fprintf('   mean pos: (%.1f, %.1f) px | fixation #%d\n', ...
                    mean(x(s:e),'omitnan'), mean(y(s:e),'omitnan'), fixNo(ri));
            case "saccade"
                amp = hypot(x(e)-x(s), y(e)-y(s));
                v = hypot(diff(x(s:e)), diff(y(s:e)))*fs;
                fprintf('   amplitude: %.1f px | peak speed: %.0f px/s\n', ...
                    amp, max([v(:); 0]));
            otherwise
                fprintf('   blink/interpolated samples here: %d of %d\n', ...
                    sum(blk(s:e)), e-s+1);
        end
    end
end
