function fig = scrollIEDs(taskDir, varargin)
%SCROLLIEDS  Interactive scroll-through review + curation of detectIEDs output.
%
%   fig = scrollIEDs(taskDir, ...)
%
%   Scrollable multichannel viewer: channels stacked over a moving time window
%   with detections as coloured ticks --
%       detector 1 = blue,  detector 2 = red,  both (co-detected) = purple,
%       rejected = grey with an x.
%   Navigate:
%       left / right arrows : step the time window back / forward
%       up / down arrows    : previous / next page of channels
%       n / p               : jump to next / previous detection
%       + / -               : amplitude gain
%       f                   : cycle markers  det1 -> det2 -> both
%   Curate:
%       CLICK a tick        : toggle that detection rejected / kept
%       s                   : save the curated set (see below)
%
%   Saving (key 's') writes to <IEDsRoot>/curated:
%       <sub>_block<b>_detector1_clean.csv / _detector2_clean.csv  (kept only)
%       <sub>_block<b>_rejected.csv                                (rejected)
%       <sub>_block<b>_curation.mat                                (resume state)
%   Re-opening the viewer reloads that curation so you can continue.
%
%   NAME-VALUE (defaults)
%     'IEDsRoot'          ''     default <taskDir>/IEDs
%     'Detector'          [1 2]  which detector markers to show first
%     'WinSec'            10     seconds shown per screen
%     'ChPerPage'         20     channels shown per screen
%     'Start'             []     start time (s); default first detection
%     'ConcordanceTolMs'  50     co-detection window for the 'both' colour
%     'ApplyNotch'        true   passed to ieeg_common on reload
%
%   Requires ieeg_common / ieeg_reref on the path (repo src/ieeg).
%
%   See also DETECTIEDS, REVIEWIEDS, FILTERIEDS

ip = inputParser;
ip.addParameter('IEDsRoot','');
ip.addParameter('Detector',[1 2]);
ip.addParameter('WinSec',10);
ip.addParameter('ChPerPage',20);
ip.addParameter('Start',[]);
ip.addParameter('ConcordanceTolMs',50);
ip.addParameter('ApplyNotch',true);
ip.parse(varargin{:});
opt = ip.Results;
assert(~isempty(which('ieeg_common')), 'ieeg_common must be on the path (repo src/ieeg).');

iedRoot = opt.IEDsRoot; if isempty(iedRoot), iedRoot = fullfile(taskDir,'IEDs'); end
[E1, meta1] = loadDetTable(fullfile(iedRoot,'detector_1'), 1);
[E2, meta2] = loadDetTable(fullfile(iedRoot,'detector_2'), 2);
assert(~isempty(meta1) || ~isempty(meta2), ...
    'No detector output under %s (run detectIEDs first).', iedRoot);
meta = meta1; if isempty(meta), meta = meta2; end
stem = sprintf('%s_block%d', meta.subID, meta.block);

fprintf('Reloading %s ...\n', meta.edfPath);
D = ieeg_common(meta.edfPath, 0, Inf, 'PadSec',0, 'ApplyNotch',opt.ApplyNotch);
[data, labels] = ieeg_reref(D.data, D.labels, meta.referencing);
labels = labels(:); data = cleanNaN(double(data));
fs = D.fs; t0 = D.t(1); nCh = size(data,1); nT = size(data,2);
durSec = nT/fs;

[E1, E2] = markCo(E1, E2, opt.ConcordanceTolMs/1000);
Ev = buildEvents(E1, E2, string(labels));

% rejection state, resumed from a prior curation if present
rejected = false(numel(Ev.t),1);
curFile  = fullfile(iedRoot,'curated',[stem '_curation.mat']);
if exist(curFile,'file')==2
    Q = load(curFile);
    if isfield(Q,'rejected') && numel(Q.rejected)==numel(rejected)
        rejected = Q.rejected;
        fprintf('Resumed curation: %d already rejected.\n', sum(rejected));
    end
end

% ---- view state ----------------------------------------------------------
ampScale = 6*median(std(data,0,2,'omitnan'),'omitnan');
if ~isfinite(ampScale) || ampScale==0, ampScale = 100; end
chStart   = 1;
winSec    = opt.WinSec;
chPerPage = min(opt.ChPerPage, nCh);
showDet   = opt.Detector;
if isempty(opt.Start)
    if ~isempty(Ev.t), tStart = max(0, min(Ev.t)-winSec/2); else, tStart = 0; end
else
    tStart = opt.Start;
end
col1 = [0 0.45 0.85]; col2 = [0.85 0.2 0.2]; colB = [0.5 0 0.6]; colR = [0.6 0.6 0.6];

fig = figure('Color','w','Name','scrollIEDs','NumberTitle','off', ...
    'Position',[60 60 1320 860], 'KeyPressFcn',@onKey, 'WindowButtonDownFcn',@onClick);
ax  = axes('Parent',fig,'Position',[0.08 0.12 0.90 0.82]);
sldMax = max(durSec-winSec, 0.001);
sld = uicontrol(fig,'Style','slider','Units','normalized', ...
    'Position',[0.08 0.035 0.90 0.03], 'Min',0,'Max',sldMax, ...
    'Value',min(max(tStart,0),sldMax), 'Callback',@onSlider);
redraw();

% ========================= nested callbacks ==============================
    function redraw()
        cla(ax); hold(ax,'on');
        chs = chStart:min(chStart+chPerPage-1, nCh);
        s0 = max(1, round((tStart - t0)*fs)+1);
        s1 = min(nT, s0 + round(winSec*fs) - 1);
        if s1 <= s0, return; end
        tt = t0 + (s0-1:s1-1)/fs;
        for k = 1:numel(chs)
            c = chs(k); off = numel(chs)-k+1;
            y = data(c, s0:s1); y = (y-mean(y))/ampScale + off;
            plot(ax, tt, y, 'Color',[.12 .12 .16], 'LineWidth',0.4, 'HitTest','off');
            sel = find(Ev.row==c & Ev.t>=tt(1) & Ev.t<=tt(end) & ismember(Ev.det, showDet));
            for j = 1:numel(sel)
                e = sel(j);
                if rejected(e), cc = colR;
                elseif Ev.co(e), cc = colB;
                elseif Ev.det(e)==1, cc = col1; else, cc = col2; end
                plot(ax, [Ev.t(e) Ev.t(e)], off+[-0.45 0.45], 'Color',cc, 'LineWidth',1.3, 'HitTest','off');
                if rejected(e)
                    plot(ax, Ev.t(e), off+0.45, 'x', 'Color',colR, 'MarkerSize',6, 'HitTest','off');
                end
            end
        end
        set(ax,'YTick',1:numel(chs),'YTickLabel',flip(labels(chs)),'FontSize',7);
        ylim(ax,[0 numel(chs)+1]); xlim(ax,[tt(1) tt(end)]);
        xlabel(ax,'EDF time (s)');
        title(ax, sprintf(['%s blk %d   ch %d-%d/%d   %.1f-%.1f s   gain x%.2g   ' ...
            'rejected %d   (click a tick to reject,  s: save,  n/p: events,  +/-: gain,  f: detector)'], ...
            meta.subID, meta.block, chs(1), chs(end), nCh, tt(1), tt(end), 1/ampScale, sum(rejected)), ...
            'FontSize',9, 'Interpreter','none');
        text(ax,0.002,1.008,'det1','Units','normalized','Color',col1,'FontWeight','bold','FontSize',8,'VerticalAlignment','bottom');
        text(ax,0.050,1.008,'det2','Units','normalized','Color',col2,'FontWeight','bold','FontSize',8,'VerticalAlignment','bottom');
        text(ax,0.098,1.008,'both','Units','normalized','Color',colB,'FontWeight','bold','FontSize',8,'VerticalAlignment','bottom');
        text(ax,0.146,1.008,'rejected','Units','normalized','Color',colR,'FontWeight','bold','FontSize',8,'VerticalAlignment','bottom');
        set(sld,'Value', min(max(tStart,0), get(sld,'Max')));
    end

    function onKey(~, ev)
        switch ev.Key
            case 'rightarrow', tStart = min(tStart+winSec*0.8, max(durSec-winSec,0));
            case 'leftarrow',  tStart = max(tStart-winSec*0.8, 0);
            case 'downarrow',  chStart = min(chStart+chPerPage, max(nCh-chPerPage+1,1));
            case 'uparrow',    chStart = max(chStart-chPerPage, 1);
            case 'n', tStart = jumpEvent(tStart, +1);
            case 'p', tStart = jumpEvent(tStart, -1);
            case {'add','equal'},       ampScale = ampScale/1.4;
            case {'subtract','hyphen'}, ampScale = ampScale*1.4;
            case 'f'
                if isequal(showDet,[1 2]), showDet = 1;
                elseif isequal(showDet,1), showDet = 2;
                else, showDet = [1 2]; end
            case 's', saveCurated();
            otherwise, return;
        end
        redraw();
    end

    function onClick(~, ~)
        cp = get(ax,'CurrentPoint'); xc = cp(1,1); yc = cp(1,2);
        xl = xlim(ax); yl = ylim(ax);
        if xc<xl(1) || xc>xl(2) || yc<yl(1) || yc>yl(2), return; end
        chs = chStart:min(chStart+chPerPage-1, nCh);
        winLo = xl(1); winHi = xl(2);
        cand = find(Ev.t>=winLo & Ev.t<=winHi & ismember(Ev.row,chs) & ismember(Ev.det, showDet));
        if isempty(cand), return; end
        [~, kk] = ismember(Ev.row(cand), chs);
        off = numel(chs) - kk + 1;
        d = sqrt(((Ev.t(cand)-xc)/winSec).^2 + (off-yc).^2);
        [dm, mi] = min(d);
        if dm <= 0.6
            e = cand(mi); rejected(e) = ~rejected(e); redraw();
        end
    end

    function onSlider(src, ~), tStart = get(src,'Value'); redraw(); end

    function ts = jumpEvent(cur, dir)
        te = sort(Ev.t(ismember(Ev.det, showDet) & ~rejected));
        if isempty(te), ts = cur; return; end
        if dir > 0, nx = te(find(te > cur+1e-6, 1));
        else,       nx = te(find(te < cur-1e-6, 1, 'last')); end
        if isempty(nx), ts = cur; else, ts = max(0, nx - winSec/2); end
    end

    function saveCurated()
        outC = fullfile(iedRoot,'curated');
        if exist(outC,'dir') ~= 7, mkdir(outC); end
        keep = ~rejected;
        for dd = [1 2]
            m = Ev.det==dd & keep;
            Tk = table(Ev.label(m), Ev.t(m), 'VariableNames', {'label','t_sec'});
            writetable(Tk, fullfile(outC, sprintf('%s_detector%d_clean.csv', stem, dd)));
        end
        Tr = table(Ev.label(rejected), Ev.t(rejected), Ev.det(rejected), ...
            'VariableNames', {'label','t_sec','detector'});
        writetable(Tr, fullfile(outC, sprintf('%s_rejected.csv', stem)));
        save(fullfile(outC, [stem '_curation.mat']), 'Ev', 'rejected');
        fprintf('Saved curated set: %d kept, %d rejected -> %s\n', sum(keep), sum(rejected), outC);
    end
end

% ============================ local helpers ==============================
function [E, meta] = loadDetTable(folder, detNum)
E = table(); meta = [];
f = dir(fullfile(folder, sprintf('*_detector%d.mat', detNum)));
if isempty(f), return; end
M = load(fullfile(f(1).folder, f(1).name));
if isfield(M,'meta'), meta = M.meta; end
if detNum == 1 && isfield(M,'T1') && ~isempty(M.T1)
    E = table(string(M.T1.label), M.T1.peak_sec, 'VariableNames', {'label','t'});
elseif detNum == 2 && isfield(M,'T2') && ~isempty(M.T2)
    E = table(string(M.T2.label), M.T2.pos_sec, 'VariableNames', {'label','t'});
end
end

function X = cleanNaN(X)
for c = 1:size(X,1)
    bad = ~isfinite(X(c,:));
    if all(bad), X(c,:) = 0;
    elseif any(bad)
        g = find(~bad); X(c,bad) = interp1(g, X(c,g), find(bad), 'linear','extrap');
    end
end
end

function [E1, E2] = markCo(E1, E2, tol)
if isempty(E1) || isempty(E2)
    if ~isempty(E1), E1.co = false(height(E1),1); end
    if ~isempty(E2), E2.co = false(height(E2),1); end
    return;
end
co1 = false(height(E1),1); co2 = false(height(E2),1);
labs = intersect(unique(E1.label), unique(E2.label));
for i = 1:numel(labs)
    a = find(E1.label==labs(i)); b = find(E2.label==labs(i));
    ta = E1.t(a); tb = E2.t(b);
    for k = 1:numel(a), if ~isempty(tb) && min(abs(ta(k)-tb))<=tol, co1(a(k))=true; end, end
    for k = 1:numel(b), if ~isempty(ta) && min(abs(tb(k)-ta))<=tol, co2(b(k))=true; end, end
end
E1.co = co1; E2.co = co2;
end

function Ev = buildEvents(E1, E2, labStr)
row = []; t = []; det = []; co = []; lab = strings(0,1);
if ~isempty(E1)
    [tf, loc] = ismember(E1.label, labStr);
    row=[row; loc(tf)]; t=[t; E1.t(tf)]; det=[det; ones(sum(tf),1)];
    co=[co; getco(E1,tf)]; lab=[lab; E1.label(tf)];
end
if ~isempty(E2)
    [tf, loc] = ismember(E2.label, labStr);
    row=[row; loc(tf)]; t=[t; E2.t(tf)]; det=[det; 2*ones(sum(tf),1)];
    co=[co; getco(E2,tf)]; lab=[lab; E2.label(tf)];
end
Ev = struct('row',row, 't',t, 'det',det, 'co',logical(co), 'label',lab);
end

function c = getco(E, tf)
if ismember('co', E.Properties.VariableNames), c = E.co(tf); else, c = false(sum(tf),1); end
end
