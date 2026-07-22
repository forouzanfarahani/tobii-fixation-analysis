function S = reviewIEDs(taskDir, varargin)
%REVIEWIEDS  Visual QC of IEDs from detectIEDs: snippet montages + agreement.
%
%   S = reviewIEDs(taskDir, ...)
%
%   Reads the detectIEDs output under <taskDir>/IEDs/detector_1 and
%   /detector_2 (the *_detectorN.mat files), reloads the SAME EDF recorded in
%   their meta (meta.edfPath) through ieeg_common, and writes QC figures under
%   <taskDir>/IEDs/review:
%
%     * montage PNG pages -- a grid of events, each showing the raw signal in a
%       +/-WinSec window on the detected channel (with same-shank neighbours
%       for spatial context), the detection marked at t=0, and a star in the
%       title when the OTHER detector co-detected it (same channel, within
%       ConcordanceTolMs). This is the eyeball check: real IEDs are sharp, have
%       a spatial field on neighbours, and are often caught by both detectors;
%       single-channel blips / flat lines / 60 Hz bursts are artifacts.
%     * concordance summary -- printed and saved: how many events the two
%       detectors share vs detect alone, overall and per channel.
%
%   NAME-VALUE (defaults)
%     'Detector'         [1 2]    which detector(s) to montage
%     'NSnippets'        48       events per detector montage (sampled)
%     'PerPage'          12       subplots per PNG page (e.g. 3x4)
%     'WinSec'           0.5      half-window around each detection (s)
%     'Select'           'random' 'random' | 'strong' | 'first'
%     'Seed'             1        rng seed for 'random' selection
%     'ShowNeighbors'    true     overlay same-shank +/-1 contacts (grey)
%     'ConcordanceTolMs' 50       match window between the two detectors (ms)
%     'Channels'         {}       restrict to these channel labels ({} = all)
%     'ApplyNotch'       true     passed to ieeg_common on reload
%     'OutDir'           ''       default <taskDir>/IEDs/review
%
%   Requires ieeg_common / ieeg_reref on the path (repo src/ieeg).
%
%   See also DETECTIEDS

ip = inputParser;
ip.addParameter('Detector', [1 2]);
ip.addParameter('NSnippets', 48);
ip.addParameter('PerPage', 12);
ip.addParameter('WinSec', 0.5);
ip.addParameter('Select', 'random');
ip.addParameter('Seed', 1);
ip.addParameter('ShowNeighbors', true);
ip.addParameter('ConcordanceTolMs', 50);
ip.addParameter('Channels', {});
ip.addParameter('ApplyNotch', true);
ip.addParameter('OutDir', '');
ip.addParameter('IEDsRoot', '');
ip.parse(varargin{:});
opt = ip.Results;
assert(~isempty(which('ieeg_common')), 'ieeg_common must be on the path (repo src/ieeg).');

iedRoot = opt.IEDsRoot; if isempty(iedRoot), iedRoot = fullfile(taskDir, 'IEDs'); end
outDir  = opt.OutDir; if isempty(outDir), outDir = fullfile(iedRoot, 'review'); end
if exist(outDir,'dir') ~= 7, mkdir(outDir); end

% ---- load both detectors' event lists (normalised to label,t,val) --------
[E1, meta1] = loadDetTable(fullfile(iedRoot,'detector_1'), 1);
[E2, meta2] = loadDetTable(fullfile(iedRoot,'detector_2'), 2);
assert(~isempty(meta1) || ~isempty(meta2), ...
    'No detector output found under %s (run detectIEDs first).', iedRoot);
meta = meta1; if isempty(meta), meta = meta2; end

% optional channel restriction
if ~isempty(opt.Channels)
    keepLab = string(opt.Channels);
    if ~isempty(E1), E1 = E1(ismember(E1.label, keepLab), :); end
    if ~isempty(E2), E2 = E2(ismember(E2.label, keepLab), :); end
end

% ---- reload the SAME signal the detectors saw ----------------------------
fprintf('Reloading %s ...\n', meta.edfPath);
D = ieeg_common(meta.edfPath, 0, Inf, 'PadSec', 0, 'ApplyNotch', opt.ApplyNotch);
[data, labels] = ieeg_reref(D.data, D.labels, meta.referencing);
labels = labels(:);
fs = D.fs; t0 = D.t(1);
data = cleanNaN(double(data));            % interpolate gaps for clean display
nT   = size(data,2);

% ---- cross-detector concordance (per channel, within tol) ----------------
tol = opt.ConcordanceTolMs/1000;
[E1, E2, conc] = concordance(E1, E2, tol);
printConcordance(conc, opt.ConcordanceTolMs);
save(fullfile(outDir, 'concordance.mat'), 'conc');
if ~isempty(conc.perChannel)
    writetable(conc.perChannel, fullfile(outDir, 'concordance_per_channel.csv'));
end

% ---- montage per detector ------------------------------------------------
W = round(opt.WinSec*fs);
S = struct('concordance', conc, 'pages', {{}});
sub = meta.subID; blk = meta.block;
for det = opt.Detector(:)'
    if det==1, E = E1; else, E = E2; end
    if isempty(E) || height(E)==0
        fprintf('Detector %d: no events to montage.\n', det); continue;
    end
    idxSel = selectEvents(E, opt.NSnippets, opt.Select, opt.Seed);
    nPage  = ceil(numel(idxSel)/opt.PerPage);
    nr = floor(sqrt(opt.PerPage)); nc = ceil(opt.PerPage/nr);
    for p = 1:nPage
        these = idxSel((p-1)*opt.PerPage + 1 : min(p*opt.PerPage, numel(idxSel)));
        f = figure('Color','w','Position',[60 60 1400 900],'Visible','off');
        for q = 1:numel(these)
            e  = these(q);
            ci = find(strcmp(labels, char(E.label(e))), 1);
            ax = subplot(nr, nc, q); hold(ax,'on');
            if isempty(ci)
                title(ax, sprintf('%s (not in reload)', char(E.label(e)))); axis(ax,'off'); continue;
            end
            s0 = round((E.t(e) - t0)*fs) + 1;
            lo = max(1, s0-W); hi = min(nT, s0+W);
            tt = ((lo:hi) - s0)/fs*1000;                     % ms rel. detection
            if opt.ShowNeighbors
                for nb = neighborRows(labels, ci)
                    plot(ax, tt, data(nb, lo:hi), 'Color',[.7 .7 .78], 'LineWidth',0.4);
                end
            end
            plot(ax, tt, data(ci, lo:hi), 'Color',[.10 .12 .16], 'LineWidth',0.9);
            xline(ax, 0, 'r-');
            coStr = ''; if E.co(e), coStr = '  *both'; end
            title(ax, sprintf('%s  %.1fs  v=%.2g%s', char(E.label(e)), E.t(e), E.val(e), coStr), ...
                'FontSize',8, 'Interpreter','none');
            set(ax,'XTick',[-500 0 500],'FontSize',7); xlim(ax,[tt(1) tt(end)]);
        end
        sgtitle(sprintf('%s block %d  --  detector %d  (page %d/%d, %s)  * = co-detected', ...
            sub, blk, det, p, nPage, opt.Select), 'FontSize',11, 'Interpreter','none');
        png = fullfile(outDir, sprintf('%s_block%d_detector%d_montage_p%02d.png', sub, blk, det, p));
        try, exportgraphics(f, png, 'Resolution',130); catch, print(f, png, '-dpng'); end
        close(f);
        S.pages{end+1} = png;
        fprintf('  wrote %s\n', png);
    end
end
fprintf('\nReview figures under %s\n', outDir);
end

% =========================================================================
function [E, meta] = loadDetTable(folder, detNum)
E = table(); meta = [];
f = dir(fullfile(folder, sprintf('*_detector%d.mat', detNum)));
if isempty(f), return; end
M = load(fullfile(f(1).folder, f(1).name));
if isfield(M,'meta'), meta = M.meta; end
if detNum == 1 && isfield(M,'T1') && ~isempty(M.T1)
    E = table(string(M.T1.label), M.T1.peak_sec, M.T1.peakNormedPower, ...
        'VariableNames', {'label','t','val'});
elseif detNum == 2 && isfield(M,'T2') && ~isempty(M.T2)
    % use the detector's significance 'weight' as val when present (varies,
    % so 'strong' selection is meaningful); fall back to type_con otherwise.
    if ismember('weight', M.T2.Properties.VariableNames) && any(isfinite(M.T2.weight))
        v = M.T2.weight;
    else
        v = M.T2.type_con;
    end
    E = table(string(M.T2.label), M.T2.pos_sec, v, 'VariableNames', {'label','t','val'});
end
end

% =========================================================================
function X = cleanNaN(X)
for c = 1:size(X,1)
    bad = ~isfinite(X(c,:));
    if all(bad), X(c,:) = 0;
    elseif any(bad)
        g = find(~bad); X(c,bad) = interp1(g, X(c,g), find(bad), 'linear','extrap');
    end
end
end

% =========================================================================
function [E1, E2, conc] = concordance(E1, E2, tol)
% mark E.co = detected by the other detector on the same channel within tol
n1 = height(E1); n2 = height(E2);
co1 = false(n1,1); co2 = false(n2,1);
labsBoth = intersect(unique(E1.label), unique(E2.label));
for i = 1:numel(labsBoth)
    lab = labsBoth(i);
    a = find(E1.label==lab); b = find(E2.label==lab);
    ta = E1.t(a); tb = E2.t(b);
    for k = 1:numel(a)
        if ~isempty(tb) && min(abs(ta(k)-tb)) <= tol, co1(a(k)) = true; end
    end
    for k = 1:numel(b)
        if ~isempty(ta) && min(abs(tb(k)-ta)) <= tol, co2(b(k)) = true; end
    end
end
if n1>0, E1.co = co1; end
if n2>0, E2.co = co2; end

% per-channel summary
allLab = unique([E1.label; E2.label]);
n1c = zeros(numel(allLab),1); n2c = n1c; bothc = n1c;
for i = 1:numel(allLab)
    n1c(i)  = sum(E1.label==allLab(i));
    n2c(i)  = sum(E2.label==allLab(i));
    bothc(i)= sum(E1.label==allLab(i) & E1.co);   % det1 events co-detected
end
conc = struct();
conc.n1 = n1; conc.n2 = n2;
conc.det1_co = sum(co1); conc.det2_co = sum(co2);
conc.tolMs = tol*1000;
if ~isempty(allLab)
    conc.perChannel = table(allLab, n1c, n2c, bothc, ...
        'VariableNames', {'label','det1','det2','det1_co_det2'});
else
    conc.perChannel = table();
end
end

% =========================================================================
function printConcordance(conc, tolMs)
fprintf('\n=========== detector concordance (+/-%g ms) ===========\n', tolMs);
fprintf('detector 1 events : %d  (%d also in det2, %.0f%%)\n', conc.n1, conc.det1_co, pct(conc.det1_co,conc.n1));
fprintf('detector 2 events : %d  (%d also in det1, %.0f%%)\n', conc.n2, conc.det2_co, pct(conc.det2_co,conc.n2));
fprintf('Events both detectors agree on are the most trustworthy; the\n');
fprintf('detector-only events are where to focus the visual review.\n');
fprintf('=======================================================\n');
end
function y = pct(a,b), if b==0, y=0; else, y=100*a/b; end, end

% =========================================================================
function idx = selectEvents(E, N, mode, seed)
n = height(E); N = min(N, n);
switch lower(mode)
    case 'strong'
        [~, ord] = sort(abs(E.val), 'descend'); idx = ord(1:N);
    case 'first'
        idx = (1:N)';
    otherwise   % random, seeded, spread across channels where possible
        rng(seed);
        idx = randperm(n, N)';
end
idx = sort(idx);
end

% =========================================================================
function rows = neighborRows(labels, ci)
% same-shank contacts at +/-1 numeric index (for spatial context)
rows = [];
tok = regexp(labels{ci}, '^([A-Za-z]+''?)(\d+)$', 'tokens', 'once');
if isempty(tok), return; end
shank = tok{1}; num = str2double(tok{2});
for want = [num-1, num+1]
    tgt = sprintf('%s%d', shank, want);
    r = find(strcmp(labels, tgt), 1);
    if ~isempty(r), rows(end+1) = r; end %#ok<AGROW>
end
end
