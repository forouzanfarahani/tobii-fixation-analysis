function out = fig_naive_vs_unfold(varargin)
%FIG_NAIVE_VS_UNFOLD  What did deconvolution actually buy us?
%
%   Puts the naive fixation-locked average next to the deconvolved face
%   kernel, on the same contacts, with the same baseline correction, so the
%   only difference between the two curves is the deconvolution itself.
%
%   Panel A  both curves on one y-axis. The deconvolved kernel is nearly
%            flat at the scale of the raw average.
%   Panel B  the deconvolved kernel at its own scale, with the raw average
%            scaled down by the peak ratio. The time course survives.
%   Panel C  why: face fixations are not eye-movement-matched to non-face
%            fixations, and the difference is on exactly the variables the
%            fixation model regresses out.
%
%   The naive averages come from the pooled HGA files written by the
%   non-deconvolved pipeline; nothing here has to be refit.
%
%   OUT = FIG_NAIVE_VS_UNFOLD(...) also returns a struct with the matched
%   contact table, the group means and every printed statistic.
%
%   FIG_NAIVE_VS_UNFOLD('Name',value,...) options:
%
%       'UnfoldDir'  folder with the *_cascade_*.mat fits
%       'NaiveDir'   folder with the *_hga_face_pooled_amb-face.mat averages
%       'CoordDir'   folder with <SUB>/coordinates.csv
%       'FaceFixDir' folder with <SUB>_movie_block_2_movie_<m>_face.csv
%       'SacFixDir'  folder with <SUB>_movie_block_2_movie_<m>_events.csv
%       'Subs'       subjects that have BOTH a naive average and a cascade fit
%       'Movies'     movie numbers for the fixation statistics       ([1 2 3])
%       'Regions'    regions to average over                    ({'PHG','FUS'})
%       'BaseWin'    baseline window applied to both curves    ([-0.30 -0.05])
%       'PostWin'    window the peak ratio is measured in       ([0.05 0.50])
%       'Suffix'     cascade filename suffix
%       'OutFile'    PNG to write ('' skips saving)
%
%   No toolboxes required: the Pearson correlation, the Gaussian kernel
%   density and the Mann-Whitney test are all implemented below.

%% ---------------------------------------------------------------- config
ip = inputParser;
ip.addParameter('UnfoldDir',  'D:\Data\eyetracking_data\ieeg_hga_unfold_face');
ip.addParameter('NaiveDir',   'D:\Data\eyetracking_data\ieeg_hga_face');
ip.addParameter('CoordDir',   'D:\Data\eyetracking_data\dk_d3_T1-based');
ip.addParameter('FaceFixDir', 'D:\Data\eyetracking_data\face_fix');
ip.addParameter('SacFixDir',  'D:\Data\eyetracking_data\sac_fix');
ip.addParameter('Subs',    {'NY946','NY960','NY961','NY969'});
ip.addParameter('Movies',  [1 2 3]);
ip.addParameter('Regions', {'PHG','FUS'});
ip.addParameter('BaseWin', [-0.30 -0.05]);
ip.addParameter('PostWin', [0.05 0.50]);
ip.addParameter('Suffix',  'spl4_cut_catmi_fs512_bipolar');
ip.addParameter('OutFile', 'deck_naive_vs_unfold.png');
ip.parse(varargin{:});
o = ip.Results;

% deck palette
TEAL   = [ 14 124 134]/255;
INK    = [ 32  39  46]/255;
MUTED  = [ 81  96 107]/255;
CARD   = [242 246 248]/255;
BORDER = [216 224 229]/255;
CORAL  = [214  69  80]/255;
GREY   = [154 167 176]/255;

%% ------------------------------------------- naive and deconvolved, paired
R = collectPairs(o);
fprintf('matched contacts  : %d across %d patients\n', ...
    numel(R), numel(unique({R.sub})));
regs = unique({R.region});
for k = 1:numel(regs)
    fprintf('   %-4s %d\n', regs{k}, sum(strcmp({R.region}, regs{k})));
end

keep = ismember({R.region}, o.Regions);
G = R(keep);
assert(~isempty(G), 'No contact in %s.', strjoin(o.Regions, '+'));

t  = G(1).t;
Nv = vertcat(G.naive);
Dv = vertcat(G.deconv);
nG = numel(G);

mN = mean(Nv,1);  sN = std(Nv,0,1)/sqrt(nG);
mD = mean(Dv,1);  sD = std(Dv,0,1)/sqrt(nG);

post  = t >= o.PostWin(1) & t <= o.PostWin(2);
pkN   = max(abs(mN(post)));
pkD   = max(abs(mD(post)));
ratio = pkN / pkD;
rShape = pearson(mN, mD);

fprintf('\n%s: %d contacts, %d patients\n', strjoin(o.Regions,'+'), ...
    nG, numel(unique({G.sub})));
fprintf('  post-window peak  naive %.4f  deconv %.4f  ratio %.1fx\n', pkN, pkD, ratio);
fprintf('  group-mean curves r = %.3f\n', rShape);
rr = arrayfun(@(g) pearson(g.naive, g.deconv), G);
fprintf('  per-contact r     median %.3f\n', median(rr));

%% ------------------------------------------------- fixation-level statistics
F = fixationStats(o);
isF = F.face == 1;
[pAmp, medAmpF, medAmpN] = rankSum(F.amp(isF),  F.amp(~isF));
[pDur, medDurF, medDurN] = rankSum(F.dur(isF),  F.dur(~isF));
[pIsi, medIsiF, medIsiN] = rankSum(F.isi(isF),  F.isi(~isF));
fprintf('\nfixations: %d (face %d, non-face %d) across %d patients\n', ...
    numel(F.face), sum(isF), sum(~isF), numel(unique(F.sub)));
fprintf('  saccade amplitude  face %6.1f px  non-face %6.1f px  p = %.3g\n', ...
    medAmpF, medAmpN, pAmp);
fprintf('  dwell time         face %6.1f ms  non-face %6.1f ms  p = %.3g\n', ...
    medDurF, medDurN, pDur);
fprintf('  preceding ISI      face %6.3f s   non-face %6.3f s   p = %.3g\n', ...
    medIsiF, medIsiN, pIsi);

%% ------------------------------------------------------------- the figure
fig = figure('Color','w','Units','inches','Position',[1 1 13.2 4.15]);
set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial');

axA  = axes(fig,'Position',[0.0500 0.128 0.2869 0.687]);
axB  = axes(fig,'Position',[0.4146 0.128 0.2869 0.687]);
axC1 = axes(fig,'Position',[0.7792 0.570 0.2028 0.245]);
axC2 = axes(fig,'Position',[0.7792 0.128 0.2028 0.245]);

% ---- A: one axis, true scale ------------------------------------------
yl = padLim([mN-sN, mN+sN, mD]);
frameAx(axA, yl, CARD, BORDER, GREY);
band(axA, t, mN, sN, CORAL);
h1 = plot(axA, t, mN, '-', 'Color', CORAL, 'LineWidth', 2.4);
h2 = plot(axA, t, mD, '-', 'Color', TEAL,  'LineWidth', 2.2);
hold(axA,'off');
finishAx(axA, yl, BORDER, MUTED, INK);
legend(axA, [h1 h2], {'raw fixation-locked average','deconvolved face kernel'}, ...
    'Location','southeast','Box','off','TextColor',MUTED);
head(axA, 'Plotted on one axis, the deconvolved kernel is nearly flat', ...
    sprintf('%d %s contacts, %d patients', nG, regionWords(o.Regions), ...
    numel(unique({G.sub}))), INK, MUTED);

% ---- B: deconvolved at its own scale ----------------------------------
yl = padLim([mD-sD, mD+sD, mN/ratio]);
frameAx(axB, yl, CARD, BORDER, GREY);
band(axB, t, mD, sD, TEAL);
h1 = plot(axB, t, mN/ratio, '--', 'Color', GREY, 'LineWidth', 1.6);
h2 = plot(axB, t, mD,       '-',  'Color', TEAL, 'LineWidth', 2.4);
hold(axB,'off');
finishAx(axB, yl, BORDER, MUTED, INK);
legend(axB, [h1 h2], {sprintf('raw average, scaled down %.0f\\times', ratio), ...
    'deconvolved face kernel'}, 'Location','southeast','Box','off','TextColor',MUTED);
head(axB, sprintf('Rescaled, the time course survives: {\\itr} = %.2f', rShape), ...
    sprintf('deconvolution cut the amplitude %.0f\\times, not the shape', ratio), ...
    INK, MUTED);

% ---- C: the eye-movement confounds ------------------------------------
densAx(axC1, F.amp(isF), F.amp(~isF), [0 500], ...
    'preceding saccade amplitude (px)', INK, GREY, MUTED, BORDER);
head(axC1, 'Why: face fixations are different events', '', INK, MUTED);
densAx(axC2, F.dur(isF), F.dur(~isF), [0 900], ...
    'dwell time (ms)', INK, GREY, MUTED, BORDER);

annotation(fig,'textbox',[0.55 0.000 0.432 0.030], 'String', sprintf( ...
    'saccade amplitude p = %.0e \\cdot dwell p = %.0e \\cdot %d fixations, %d patients', ...
    pAmp, pDur, numel(F.face), numel(unique(F.sub))), ...
    'HorizontalAlignment','right','VerticalAlignment','bottom', ...
    'EdgeColor','none','Color',MUTED,'FontSize',8,'FontName','Arial');

if ~isempty(o.OutFile)
    exportgraphics(fig, o.OutFile, 'Resolution', 200, 'BackgroundColor', 'w');
    fprintf('\nwrote %s\n', o.OutFile);
end

if nargout
    out = struct('contacts', R, 'used', G, 't', t, 'meanNaive', mN, ...
        'meanDeconv', mD, 'semNaive', sN, 'semDeconv', sD, 'ratio', ratio, ...
        'rShape', rShape, 'rPerContact', rr, 'fix', F, ...
        'pAmp', pAmp, 'pDur', pDur, 'pIsi', pIsi);
end
end


%% ======================================================== data collection
function rows = collectPairs(o)
%COLLECTPAIRS  One row per contact present in BOTH the naive average and the
%   cascade fit, with an MTL region label. Both curves get the same baseline.
rows = struct('sub',{},'ch',{},'region',{},'t',{},'naive',{},'deconv',{}, ...
              'nFace',{},'nNon',{});
for s = 1:numel(o.Subs)
    sub = o.Subs{s};

    d = dir(fullfile(o.NaiveDir, ...
        sprintf('%s_b2_m1-2-3*_hga_face_pooled_amb-face.mat', sub)));
    assert(~isempty(d), 'No naive average for %s in %s', sub, o.NaiveDir);
    Mn = load(fullfile(d(1).folder, d(1).name), 'results');
    Rn = Mn.results;

    fc = fullfile(o.UnfoldDir, sprintf('%s_b2_m1-2-3_cascade_%s.mat', sub, o.Suffix));
    assert(exist(fc,'file')==2, 'Missing fit: %s', fc);
    Mc = load(fc, 'betaFace', 'rerpT', 'channels');
    t  = Mc.rerpT(:)';
    ch = cellstr(Mc.channels);
    A  = anatMap(fullfile(o.CoordDir, sub, 'coordinates.csv'));
    bm = t >= o.BaseWin(1) & t <= o.BaseWin(2);

    for k = 1:numel(Rn)
        name = charOf(Rn(k).channel);
        i = find(strcmp(ch, name), 1);
        if isempty(i), continue; end
        reg = regionOfChannel(name, A);
        if isempty(reg), continue; end

        dv = Mc.betaFace(i,:);
        if numel(dv) ~= numel(t), dv = Mc.betaFace(:,i)'; end
        if ~all(isfinite(dv)), continue; end

        % naive difference wave, resampled onto the 512 Hz unfold time base
        nv = interp1(Rn(k).tt(:)', Rn(k).diff(:)', t, 'linear', 'extrap');

        dv = dv - mean(dv(bm));          % identical baseline for both curves,
        nv = nv - mean(nv(bm));          % so deconvolution is the only difference

        rows(end+1) = struct('sub', sub, 'ch', name, 'region', reg, ...
            't', t, 'naive', nv, 'deconv', dv, ...
            'nFace', double(Rn(k).nFace(1)), 'nNon', double(Rn(k).nNon(1))); %#ok<AGROW>
    end
end
end


function F = fixationStats(o)
%FIXATIONSTATS  Per-fixation dwell, preceding saccade amplitude and preceding
%   inter-fixation interval, split by whether the fixation landed on a face.
sub = {}; face = []; dur = []; amp = []; isi = [];
for s = 1:numel(o.Subs)
    for m = o.Movies(:)'
        ff = fullfile(o.FaceFixDir, sprintf('%s_movie_block_2_movie_%d_face.csv', o.Subs{s}, m));
        ef = fullfile(o.SacFixDir,  sprintf('%s_movie_block_2_movie_%d_events.csv', o.Subs{s}, m));
        if exist(ff,'file')~=2 || exist(ef,'file')~=2, continue; end

        T = readtable(ff, 'VariableNamingRule','preserve');
        E = readtable(ef, 'VariableNamingRule','preserve');

        T = T(T.in_movie == 1 & T.ambiguous == 0, :);
        T = sortrows(T, 'onset_s');
        S = E(strcmp(string(E.type), 'saccade'), :);
        S = sortrows(S, 'start_s');

        on = T.onset_s(:);
        % index of the last saccade that started before this fixation
        st = S.start_s(:);
        j = zeros(size(on));
        p = 0;
        for q = 1:numel(on)
            while p < numel(st) && st(p+1) < on(q)
                p = p + 1;
            end
            j(q) = p;
        end
        a = nan(size(on));
        ok = j >= 1;
        a(ok) = S.amplitude(j(ok));
        gap = nan(size(on));
        gap(ok) = on(ok) - S.end_s(j(ok));
        a(~(abs(gap) < 0.05)) = NaN;          % the saccade must abut the fixation

        sub  = [sub;  repmat(o.Subs(s), numel(on), 1)];        %#ok<AGROW>
        face = [face; double(T.on_face(:))];                   %#ok<AGROW>
        dur  = [dur;  T.dur_ms(:)];                            %#ok<AGROW>
        amp  = [amp;  a];                                      %#ok<AGROW>
        isi  = [isi;  [NaN; diff(on)]];                        %#ok<AGROW>
    end
end
keep = isi > 0 & isi < 3;                 % drops the first fixation of each movie
F.sub  = sub(keep);
F.face = face(keep);
F.dur  = dur(keep);
F.amp  = amp(keep);
F.isi  = isi(keep);
end


%% ============================================================== anatomy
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


function s = regionWords(regs)
%REGIONWORDS  {'PHG','FUS'} -> 'parahippocampal and fusiform'.
LUT = {'AMY','amygdala'; 'HPC','hippocampal'; 'PHG','parahippocampal'; ...
       'ENT','entorhinal'; 'FUS','fusiform'};
w = regs;
for k = 1:numel(regs)
    i = find(strcmp(LUT(:,1), regs{k}), 1);
    if ~isempty(i), w{k} = LUT{i,2}; end
end
if numel(w) == 1
    s = w{1};
else
    s = [strjoin(w(1:end-1), ', ') ' and ' w{end}];
end
end


function s = charOf(v)
%CHAROF  Channel names arrive as char, cellstr or string depending on vintage.
if iscell(v),   s = charOf(v{1});
elseif isstring(v), s = char(v(1));
else,           s = char(v);
end
s = strtrim(s);
end


%% ============================================================ statistics
function r = pearson(a, b)
%PEARSON  Pearson correlation without the Statistics Toolbox.
a = a(:) - mean(a(:));
b = b(:) - mean(b(:));
r = (a' * b) / sqrt((a' * a) * (b' * b));
end


function [p, medA, medB] = rankSum(a, b)
%RANKSUM  Two-sided Mann-Whitney U, normal approximation with tie correction
%   and continuity correction. Matches scipy.stats.mannwhitneyu defaults.
a = a(isfinite(a)); a = a(:);
b = b(isfinite(b)); b = b(:);
medA = median(a); medB = median(b);
n1 = numel(a); n2 = numel(b); n = n1 + n2;
[rk, tieTerm] = tiedRank([a; b]);
U  = sum(rk(1:n1)) - n1*(n1+1)/2;
mu = n1*n2/2;
sd = sqrt(n1*n2/12 * ((n + 1) - tieTerm/(n*(n-1))));
z  = (abs(U - mu) - 0.5) / sd;
p  = erfc(z/sqrt(2));                       % 2 * normcdf(-z)
end


function [rk, tieTerm] = tiedRank(x)
%TIEDRANK  Ranks with ties averaged, plus sum(t^3 - t) over tie groups.
[xs, ord] = sort(x(:));
n = numel(xs);
rk = zeros(n,1);
tieTerm = 0;
i = 1;
while i <= n
    j = i;
    while j < n && xs(j+1) == xs(i), j = j + 1; end
    rk(i:j) = (i + j) / 2;
    t = j - i + 1;
    if t > 1, tieTerm = tieTerm + t^3 - t; end
    i = j + 1;
end
rk(ord) = rk;
end


function [xs, d] = gaussKde(v, lim)
%GAUSSKDE  Gaussian kernel density, Scott bandwidth. No Statistics Toolbox.
v = v(isfinite(v)); v = v(:);
h = std(v) * numel(v)^(-1/5);
xs = linspace(lim(1), lim(2), 300);
d = sum(exp(-0.5*((xs - v)/h).^2), 1) / (numel(v) * h * sqrt(2*pi));
end


%% ================================================================ drawing
function frameAx(ax, yl, card, border, grey)
%FRAMEAX  Shaded pre-fixation window, zero lines, fixation onset marker.
hold(ax,'on');
patch(ax, [-0.30 0 0 -0.30], [yl(1) yl(1) yl(2) yl(2)], card, ...
    'EdgeColor','none');
plot(ax, [-0.30 0.90], [0 0], '-', 'Color', border, 'LineWidth', 1);
plot(ax, [0 0], yl, '-', 'Color', grey, 'LineWidth', 1);
end


function band(ax, t, m, s, col)
%BAND  Filled +/- SEM ribbon.
patch(ax, [t fliplr(t)], [m-s fliplr(m+s)], col, 'FaceAlpha', 0.16, ...
    'EdgeColor','none');
end


function finishAx(ax, yl, border, muted, ink)
xlim(ax, [-0.30 0.90]);
ylim(ax, yl);
xlabel(ax, 'time from fixation onset (s)');
ylabel(ax, 'face minus non-face (log-z)');
styleAx(ax, border, muted, ink);
end


function densAx(ax, a, b, lim, xlab, ink, grey, muted, border)
%DENSAX  Face vs non-face density with medians in the legend.
hold(ax,'on');
[xs, d1] = gaussKde(b, lim);
[~,  d2] = gaussKde(a, lim);
patch(ax, [xs fliplr(xs)], [d1 zeros(size(d1))], grey, 'FaceAlpha', 0.20, 'EdgeColor','none');
patch(ax, [xs fliplr(xs)], [d2 zeros(size(d2))], ink,  'FaceAlpha', 0.20, 'EdgeColor','none');
h1 = plot(ax, xs, d1, '-', 'Color', grey, 'LineWidth', 1.8);
h2 = plot(ax, xs, d2, '-', 'Color', ink,  'LineWidth', 1.8);
hold(ax,'off');
xlim(ax, lim);
ylim(ax, [0 1.12*max([d1 d2])]);
set(ax, 'YTick', []);
xlabel(ax, xlab);
legend(ax, [h1 h2], {sprintf('non-face (med %.0f)', median(b(isfinite(b)))), ...
                     sprintf('face (med %.0f)',     median(a(isfinite(a))))}, ...
    'Location','northeast','Box','off','TextColor',muted);
styleAx(ax, border, muted, ink);
ax.YAxis.Visible = 'off';
end


function styleAx(ax, border, muted, ink)
%STYLEAX  Deck chrome: no box, recessive spines, Arial.
set(ax, 'Box','off', 'TickDir','out', 'FontName','Arial', 'FontSize', 9, ...
        'XColor', border, 'YColor', border, 'Color','w', 'LineWidth', 0.8, ...
        'Layer','top');
ax.XAxis.Label.Color = muted;
ax.YAxis.Label.Color = muted;
ax.XAxis.Label.FontSize = 9.5;
ax.YAxis.Label.FontSize = 9.5;
ax.XRuler.TickLabelColor = muted;
ax.YRuler.TickLabelColor = muted;
ax.Title.Color = ink;
end


function head(ax, ttl, sub, ink, muted)
%HEAD  Left-aligned title with an optional muted subtitle underneath it.
if isempty(sub)
    y = 1.04;
else
    y = 1.14;
    text(ax, 0, 1.02, sub, 'Units','normalized', 'FontSize', 8.5, ...
        'Color', muted, 'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', 'FontName','Arial');
end
h = title(ax, ttl, 'FontWeight','normal', 'FontSize', 10, 'Color', ink, ...
    'FontName','Arial');
h.Units = 'normalized';
h.HorizontalAlignment = 'left';
h.Position = [0 y 0];
end


function yl = padLim(v)
%PADLIM  Data limits with a little headroom.
v = v(isfinite(v));
lo = min(v); hi = max(v);
pad = 0.08 * (hi - lo);
yl = [lo - pad, hi + pad];
end
