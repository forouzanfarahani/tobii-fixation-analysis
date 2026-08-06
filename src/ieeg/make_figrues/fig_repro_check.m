function fig_repro_check(varargin)
%FIG_REPRO_CHECK  Reproducibility figure: two preprocessing paths, same kernel.
%
%   Rebuilds the "Check 2" slide figure. Panel A scatters the signed peak of
%   the deconvolved face kernel from the per-movie 2048 Hz fits against the
%   concatenated 512 Hz fits, one point per contact. Panel B overlays the mean
%   parahippocampal kernel recovered by each path.
%
%   The two paths share nothing downstream of the raw EDF: different sampling
%   rate, different concatenation scheme, separate Unfold fits. Agreement is
%   therefore evidence that the deconvolution is recovering signal rather than
%   an artefact of one particular preprocessing chain.
%
%   FIG_REPRO_CHECK() uses the defaults below.
%   FIG_REPRO_CHECK('Name',value,...) overrides them:
%
%       'UnfoldDir'  folder holding the *_cascade_*.mat files
%       'CoordDir'   folder holding <SUB>/coordinates.csv
%       'Subs'       cellstr of subject IDs
%       'Gate'       flatness threshold, keep contact if flat < Gate  (0.85)
%       'PreWin'     pre-fixation window for the flatness ratio  ([-0.30 0])
%       'PostWin'    post-fixation window for peak and flatness   ([0.05 0.50])
%       'OldSuffix'  filename suffix of the per-movie 2048 Hz fits
%       'NewSuffix'  filename suffix of the concatenated 512 Hz fits
%       'OutFile'    PNG to write ('' skips saving)
%
%   Expects each .mat to contain betaFace (nCh x nT), rerpT (1 x nT) and
%   channels (nCh x 1 cellstr of bipolar names such as A'2-A'3).

%% ---------------------------------------------------------------- config
ip = inputParser;
ip.addParameter('UnfoldDir', 'D:\Data\eyetracking_data\ieeg_hga_unfold_face');
ip.addParameter('CoordDir',  'D:\Data\eyetracking_data\dk_d3_T1-based');
ip.addParameter('Subs', {'NY931','NY946','NY954','NY956','NY960','NY961','NY962','NY969'});
ip.addParameter('Gate', 0.85);
ip.addParameter('PreWin',  [-0.30 0]);
ip.addParameter('PostWin', [0.05 0.50]);
ip.addParameter('OldSuffix', 'spl4_cut_bipolar');
ip.addParameter('NewSuffix', 'spl4_cut_catmi_fs512_bipolar');
ip.addParameter('OutFile', 'deck_val_repro.png');
ip.parse(varargin{:});
o = ip.Results;

% deck palette
TEAL   = [ 14 124 134]/255;
INK    = [ 32  39  46]/255;
MUTED  = [ 81  96 107]/255;
BORDER = [216 224 229]/255;
GREY   = [154 167 176]/255;
GRID   = [238 242 244]/255;

%% ------------------------------------------------------- collect contacts
old = collectPath(o.OldSuffix, o);
new = collectPath(o.NewSuffix, o);

% inner join on (subject, channel) -- a contact only counts if both paths fit it
keyOld = strcat({old.sub}', '|', {old.ch}');
keyNew = strcat({new.sub}', '|', {new.ch}');
[~, iO, iN] = intersect(keyOld, keyNew, 'stable');
O = old(iO);
N = new(iN);

pkOld = [O.peak]';
pkNew = [N.peak]';
gate  = [N.flat]' < o.Gate;          % gate on the concatenated path only

r     = pearson(pkOld, pkNew);
agree = mean(sign(pkOld) == sign(pkNew));

fprintf('shared contacts   : %d across %d patients\n', ...
    numel(pkOld), numel(unique({O.sub})));
fprintf('signed peak       : r = %.3f, sign agrees on %.0f%%\n', r, 100*agree);
fprintf('pass flatness gate: %d of %d\n', sum(gate), numel(gate));

%% ------------------------------------------------------------ the figure
fig = figure('Color','w','Units','inches','Position',[1 1 11.4 3.85]);
set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial');

% Panel geometry, in normalised figure units, matching the deck layout.
axA = axes(fig,'Position',[0.0750 0.135 0.3471 0.725]);
axB = axes(fig,'Position',[0.5268 0.135 0.4582 0.725]);

% ---- A: contact-by-contact agreement ---------------------------------
hold(axA,'on');
lim = 0.05;
plot(axA, [-lim lim], [-lim lim], '--', 'Color', GREY, 'LineWidth', 1);
plot(axA, [-lim lim], [0 0], '-', 'Color', BORDER, 'LineWidth', 1);
plot(axA, [0 0], [-lim lim], '-', 'Color', BORDER, 'LineWidth', 1);
hFail = scatter(axA, pkOld(~gate), pkNew(~gate), 26, ...
    'MarkerEdgeColor', GREY, 'LineWidth', 1.1);
hPass = scatter(axA, pkOld(gate), pkNew(gate), 34, ...
    'MarkerFaceColor', TEAL, 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
hold(axA,'off');

axis(axA, [-lim lim -lim lim]);
axis(axA, 'square');
xlabel(axA, 'per-movie fit at 2048 Hz');
ylabel(axA, 'concatenated fit at 512 Hz');
legend(axA, [hFail hPass], ...
    {sprintf('fails flatness gate (%d)', sum(~gate)), ...
     sprintf('passes gate (%d)',        sum(gate))}, ...
    'Location','northwest','Box','off','TextColor',MUTED);
styleAx(axA, BORDER, MUTED, INK);
leftTitle(axA, {'Signed peak of the face kernel', ...
    sprintf('{\\itr} = %.3f \\cdot sign agrees on %.0f%% of contacts', r, 100*agree)}, INK);

% ---- B: mean parahippocampal kernel under each path -------------------
isPHG = strcmp({N.region},'PHG') & ([N.flat] < o.Gate);
phg   = N(isPHG);
assert(~isempty(phg), 'No parahippocampal contact passes the gate.');

[tRef, ~] = oneKernel(o.UnfoldDir, phg(1).sub, o.NewSuffix, phg(1).ch);
Kold = nan(numel(phg), numel(tRef));
Knew = nan(numel(phg), numel(tRef));
for k = 1:numel(phg)
    [t1, v1] = oneKernel(o.UnfoldDir, phg(k).sub, o.OldSuffix, phg(k).ch);
    [t2, v2] = oneKernel(o.UnfoldDir, phg(k).sub, o.NewSuffix, phg(k).ch);
    Kold(k,:) = interp1(t1, v1, tRef, 'linear', 'extrap');
    Knew(k,:) = interp1(t2, v2, tRef, 'linear', 'extrap');
end
mOld = mean(Kold,1);
mNew = mean(Knew,1);
rPHG = pearson(mOld(:), mNew(:));
fprintf('PHG mean curves   : %d contacts, r = %.2f\n', numel(phg), rPHG);

hold(axB,'on');
for yg = -0.025:0.005:0.005
    plot(axB, [-0.3 0.9], [yg yg], '-', 'Color', GRID, 'LineWidth', 0.6);
end
plot(axB, [-0.3 0.9], [0 0], '-', 'Color', BORDER, 'LineWidth', 1);
plot(axB, [0 0], [-1 1], '-', 'Color', GREY, 'LineWidth', 1);
h1 = plot(axB, tRef, mOld, '-',  'Color', MUTED, 'LineWidth', 2.6);
h2 = plot(axB, tRef, mNew, '--', 'Color', TEAL,  'LineWidth', 1.8);
hold(axB,'off');

xlim(axB, [-0.3 0.9]);
ylim(axB, [-0.03 0.01]);
xlabel(axB, 'time from fixation onset (s)');
ylabel(axB, 'face minus non-face high-gamma (log-z)');
lg = legend(axB, [h1 h2], {'per-movie, 2048 Hz','concatenated, 512 Hz'}, ...
    'Location','southeast','Box','off','TextColor',MUTED);
lg.NumColumns = 2;
styleAx(axB, BORDER, MUTED, INK);
leftTitle(axB, sprintf(['Parahippocampal contacts that pass the gate: ' ...
    'mean curves correlate {\\itr} = %.2f'], rPHG), INK);

if ~isempty(o.OutFile)
    exportgraphics(fig, o.OutFile, 'Resolution', 200, 'BackgroundColor', 'w');
    fprintf('wrote %s\n', o.OutFile);
end
end


%% ======================================================== local functions
function rows = collectPath(suffix, o)
%COLLECTPATH  One row per contact: region label, flatness ratio, signed peak.
rows = struct('sub',{},'ch',{},'region',{},'flat',{},'peak',{},'pt',{});
for s = 1:numel(o.Subs)
    sub = o.Subs{s};
    f = fullfile(o.UnfoldDir, sprintf('%s_b2_m1-2-3_cascade_%s.mat', sub, suffix));
    assert(exist(f,'file')==2, 'Missing fit: %s', f);
    M = load(f, 'betaFace', 'rerpT', 'channels');
    t  = M.rerpT(:)';
    ch = cellstr(M.channels);
    A  = anatMap(fullfile(o.CoordDir, sub, 'coordinates.csv'));

    pre  = t >= o.PreWin(1)  & t <  o.PreWin(2);
    post = t >= o.PostWin(1) & t <= o.PostWin(2);

    for i = 1:numel(ch)
        v = M.betaFace(i,:);
        if numel(v) ~= numel(t), v = M.betaFace(:,i)'; end
        if ~all(isfinite(v)), continue; end

        flat = sqrt(mean(v(pre).^2)) / sqrt(mean(v(post).^2));
        seg  = v(post);
        [~, j] = max(abs(seg));
        tp   = t(post);

        rows(end+1) = struct('sub', sub, 'ch', ch{i}, ...
            'region', regionOfChannel(ch{i}, A), ...
            'flat', flat, 'peak', seg(j), 'pt', tp(j)); %#ok<AGROW>
    end
end
end


function A = anatMap(coordFile)
%ANATMAP  normalised contact label -> region1 string from coordinates.csv.
T = readtable(coordFile, 'VariableNamingRule', 'preserve');
lab = string(T.label);
r1  = string(T.region1);
A = containers.Map('KeyType','char','ValueType','char');
for k = 1:numel(lab)
    key = normLabel(lab(k));
    if ~isempty(key) && ~isKey(A, key)
        A(key) = char(strtrim(r1(k)));
    end
end
end


function out = normLabel(lab)
%NORMLABEL  A'01 -> A'1.  Strips zero padding so CSV and channel names match.
lab = strtrim(char(lab));
tok = regexp(lab, "^([A-Za-z']*?)0*(\d+)$", 'tokens', 'once');
if isempty(tok)
    out = lab;
else
    out = [tok{1} num2str(str2double(tok{2}))];
end
end


function reg = regionOfChannel(chName, A)
%REGIONOFCHANNEL  First anode/cathode of a bipolar pair with an MTL label wins.
KEYS = {'amygdala','AMY'; 'hippocampus','HPC'; 'parahippocampal','PHG'; ...
        'entorhinal','ENT'; 'fusiform','FUS'};
reg = '';
parts = strsplit(chName, '-');
for p = 1:numel(parts)
    if isempty(parts{p}), continue; end
    key = normLabel(parts{p});
    if ~isKey(A, key), continue; end
    r1 = lower(A(key));
    for k = 1:size(KEYS,1)
        if contains(r1, KEYS{k,1})
            reg = KEYS{k,2};
            return
        end
    end
end
end


function [t, v] = oneKernel(unfoldDir, sub, suffix, chName)
%ONEKERNEL  Time base and face kernel for a single named contact.
M = load(fullfile(unfoldDir, sprintf('%s_b2_m1-2-3_cascade_%s.mat', sub, suffix)), ...
    'betaFace', 'rerpT', 'channels');
t = M.rerpT(:)';
i = find(strcmp(cellstr(M.channels), chName), 1);
assert(~isempty(i), 'Channel %s not found in %s / %s', chName, sub, suffix);
v = M.betaFace(i,:);
if numel(v) ~= numel(t), v = M.betaFace(:,i)'; end
end


function styleAx(ax, border, muted, ink)
%STYLEAX  Deck chrome: no box, recessive spines, Arial.
set(ax, 'Box','off', 'TickDir','out', 'FontName','Arial', 'FontSize', 9, ...
        'XColor', border, 'YColor', border, 'Color','w', 'LineWidth', 0.8);
ax.XAxis.Label.Color = muted;
ax.YAxis.Label.Color = muted;
ax.XAxis.Label.FontSize = 9.5;
ax.YAxis.Label.FontSize = 9.5;
ax.XRuler.TickLabelColor = muted;
ax.YRuler.TickLabelColor = muted;
ax.Title.Color = ink;
end


function r = pearson(a, b)
%PEARSON  Pearson correlation without the Statistics Toolbox.
a = a(:) - mean(a(:));
b = b(:) - mean(b(:));
r = (a' * b) / sqrt((a' * a) * (b' * b));
end


function leftTitle(ax, str, ink)
%LEFTTITLE  Left-aligned title sitting just above the axes, deck style.
h = title(ax, str, 'FontWeight','normal', 'FontSize', 10, 'Color', ink, ...
    'FontName','Arial');
h.Units = 'normalized';
h.HorizontalAlignment = 'left';
h.Position = [0 1.02 0];
end
