function wmRefMap = buildWmRefMap(coordFile, varargin)
%BUILDWMREFMAP  Auto-pick a white-matter reference contact for each shank.
%
%   wmRefMap = buildWmRefMap(coordFile, ...)
%
%   Reads the same coordinates.xlsx / .csv that selectContactsByAnatomy uses
%   and, for every shank, returns the contact that sits deepest in cerebral
%   white matter. That contact is the natural reference for ieeg_reref's
%   'wmref' scheme: it carries the shared / volume-conducted signal (the
%   saccade spike, common drive, reference drift) but little local activity,
%   so subtracting it keeps each contact's LOCAL high-gamma while removing the
%   shared component. Unlike 'median', it does not re-admit a broad regional
%   field, so the sign of a focal effect stays interpretable.
%
%   INPUTS
%     coordFile : path to coordinates.xlsx / .csv for one subject (same file
%                 you pass to selectContactsByAnatomy).
%
%   NAME-VALUE OPTIONS (defaults)
%     'Labels'   {}     cellstr of contacts actually present in the recording
%                       (EDF style, e.g. D.labels). WM picks are restricted to
%                       these so the chosen reference is guaranteed to exist.
%                       Leave empty to consider every contact in the file.
%     'Shanks'   {}     cellstr of shanks to cover (e.g. {'A''','B','B''}).
%                       Empty = every shank found.
%     'MinWMPct' 40     a contact must be at least this % white matter to be
%                       accepted. Below it the shank is reported and skipped
%                       (its channels would be DROPPED by wmref), so you can
%                       pick one by hand.
%     'StripPadding' true  'B''06' in the file -> 'B''6' to match EDF labels.
%     'Verbose'  true
%
%   OUTPUT
%     wmRefMap : Nx2 cell, {shank, WMcontactLabel}, ready to pass as the 4th
%                argument to ieeg_reref(data, labels, 'wmref', wmRefMap).
%
%   White matter is detected from the FreeSurfer assignment string: anything
%   matching 'Cerebral-White-Matter' or a wmparc gyral WM label ('wm-lh-...',
%   'wm-rh-...'). Ventricle / Unknown / out-of-brain are NOT treated as WM.
%
%   You can always override: build the map, inspect the printout, and edit any
%   row, or hand-write the whole cell array yourself.
%
%   See also SELECTCONTACTSBYANATOMY, IEEG_REREF, MATCHREREFLABELS

p = inputParser;
p.addParameter('Labels',       {},   @(x) iscell(x) || isstring(x));
p.addParameter('Shanks',       {},   @(x) iscell(x) || isstring(x));
p.addParameter('MinWMPct',     40,   @(x) isnumeric(x) && isscalar(x));
p.addParameter('StripPadding', true, @islogical);
p.addParameter('Verbose',      true, @islogical);
p.parse(varargin{:});
opt = p.Results;

wantLabels = cellstr(string(opt.Labels));
wantShanks = cellstr(string(opt.Shanks));
if opt.StripPadding
    wantLabels = stripPad(wantLabels);
end

% ---- read table + find (pct, region) column pairs --------------------
C  = readAnatTable(coordFile);
vn = C.Properties.VariableNames;
if ismember('labels', vn),     labCol = 'labels';
elseif ismember('label', vn),  labCol = 'label';
else, error('buildWmRefMap:noLabel','No "labels"/"label" column in %s', coordFile);
end
pairs = findAreaPairs(vn);
if isempty(pairs)
    error('buildWmRefMap:noPairs','No percentage/region column pairs in %s', coordFile);
end

% fractions (0-1) or percent (0-100)? decide once for the whole table
allPct = [];
for r = 1:height(C)
    for a = 1:numel(pairs)
        pv = getNum(C.(pairs{a}{1})(r));
        if isscalar(pv) && ~isnan(pv), allPct(end+1) = pv; end %#ok<AGROW>
    end
end
pctScale = 1;
if ~isempty(allPct) && max(allPct) <= 1.0001, pctScale = 100; end

isWM = @(s) ~isempty(regexpi(s, 'White[-_ ]?Matter|(^|\W)wm-(lh|rh)-', 'once'));

% ---- score every contact: total white-matter percentage --------------
n = height(C);
lab = cell(n,1); labStr = strings(n,1); shank = strings(n,1); num = nan(n,1);
wmPct = zeros(n,1); topAssign = strings(n,1);
for r = 1:n
    L = getStr(C.(labCol)(r));
    if isempty(L) || strcmpi(L,'NaN'), continue; end
    if opt.StripPadding, L = stripPad({L}); L = L{1}; end
    tok = regexp(L, '^([A-Za-z]+''?)(\d+)$', 'tokens', 'once');
    if isempty(tok), continue; end

    regs = {}; pcts = [];
    for a = 1:numel(pairs)
        pv = getNum(C.(pairs{a}{1})(r));
        rv = getStr(C.(pairs{a}{2})(r));
        if ~isscalar(pv) || isnan(pv), continue; end
        if isempty(rv) || strcmpi(rv,'NaN') || isempty(strtrim(rv)), continue; end
        regs{end+1} = rv; pcts(end+1) = pv; %#ok<AGROW>
    end
    if isempty(regs), continue; end
    pcts = pcts * pctScale;
    [pcts, ord] = sort(pcts,'descend'); regs = regs(ord);

    w = 0;
    for i = 1:numel(regs), if isWM(regs{i}), w = w + pcts(i); end, end

    lab{r} = L; labStr(r) = L; shank(r) = tok{1}; num(r) = str2double(tok{2});
    wmPct(r) = w; topAssign(r) = sprintf('%s %.0f%%', regs{1}, pcts(1));
end

valid = labStr ~= "";
% restrict to contacts present in the recording, if a label list was given
if ~isempty(wantLabels)
    valid = valid & ismember(lower(labStr), lower(string(wantLabels)));
end

allShanks = unique(shank(valid & shank~=""));
if ~isempty(wantShanks)
    allShanks = allShanks(ismember(allShanks, string(wantShanks)));
end

% ---- pick the best WM contact per shank ------------------------------
wmRefMap = {}; skipped = strings(0);
if opt.Verbose
    fprintf('buildWmRefMap: %d shank(s), MinWMPct=%.0f%%\n', numel(allShanks), opt.MinWMPct);
end
for s = 1:numel(allShanks)
    sh  = allShanks(s);
    idx = find(valid & shank==sh);
    [~, ord] = sort(wmPct(idx), 'descend');       % most white matter first
    pick = idx(ord(1));
    if wmPct(pick) < opt.MinWMPct
        skipped(end+1) = sh; %#ok<AGROW>
        if opt.Verbose
            fprintf('  %-4s  no WM contact >= %.0f%% (best: %s = %.0f%% WM, %s) -- SKIPPED\n', ...
                char(sh), opt.MinWMPct, lab{pick}, wmPct(pick), char(topAssign(pick)));
        end
        continue
    end
    wmRefMap(end+1,:) = {char(sh), lab{pick}}; %#ok<AGROW>
    if opt.Verbose
        fprintf('  %-4s  ref = %-6s (%.0f%% WM; top: %s)\n', ...
            char(sh), lab{pick}, wmPct(pick), char(topAssign(pick)));
    end
end

if ~isempty(skipped)
    warning('buildWmRefMap:skipped', ...
        ['No white-matter reference for shank(s): %s. Their channels will be ' ...
         'DROPPED by wmref. Pick a contact by hand or lower MinWMPct.'], ...
        strjoin(cellstr(skipped), ', '));
end
if isempty(wmRefMap)
    error('buildWmRefMap:none', 'No white-matter reference contact found on any shank.');
end
end

% =========================================================================
function s = stripPad(c)
% 'B''06' -> 'B''6' : drop leading zeros in the numeric part (match EDF labels)
s = regexprep(c, '(?<=\D)0+(?=\d)', '');
end

% =========================================================================
function C = readAnatTable(f)
[~,~,ext] = fileparts(f);
if strcmpi(ext,'.csv'), C = readtable(f); return; end
try
    C = readtable(f);
catch ME
    alt = regexprep(f, '\.xlsx?$', '.csv');
    if exist(alt,'file')==2, C = readtable(alt);
    else, rethrow(ME); end
end
end

% =========================================================================
function pairs = findAreaPairs(vn)
pairs = {};
if all(ismember({'AR_Percentage','T1_AnatomicalRegion'}, vn))
    pairs{end+1} = {'AR_Percentage','T1_AnatomicalRegion'};
end
nums = [];
for k = 1:numel(vn)
    t = regexp(vn{k}, '^AR_(\d+)$', 'tokens', 'once');
    if ~isempty(t), nums(end+1) = str2double(t{1}); end %#ok<AGROW>
end
for nn = sort(nums)
    if mod(nn,2)==1 && ismember(sprintf('AR_%d', nn+1), vn)
        pairs{end+1} = {sprintf('AR_%d',nn), sprintf('AR_%d',nn+1)}; %#ok<AGROW>
    end
end
nums = [];
for k = 1:numel(vn)
    t = regexp(vn{k}, '^pct(\d+)$', 'tokens', 'once');
    if ~isempty(t), nums(end+1) = str2double(t{1}); end %#ok<AGROW>
end
for nn = sort(nums)
    rc = sprintf('region%d', nn);
    if ismember(rc, vn), pairs{end+1} = {sprintf('pct%d',nn), rc}; end %#ok<AGROW>
end
end

% =========================================================================
function v = getNum(x)
v = NaN;
if isempty(x), return; end
if iscell(x), if isempty(x{1}), return; end, x = x{1}; end
if isnumeric(x) || islogical(x)
    x = double(x(:)); if isempty(x), return; end, v = x(1); return
end
s = char(string(x));
m = regexp(s, '[-+]?\d*\.?\d+([eE][-+]?\d+)?', 'match', 'once');
if isempty(m), return; end
v = str2double(m);
if isempty(v) || numel(v) ~= 1, v = NaN; end
end

% =========================================================================
function s = getStr(x)
s = '';
if isempty(x), return; end
if iscell(x), if isempty(x{1}), return; end, x = x{1}; end
if isnumeric(x) || islogical(x)
    if all(isnan(double(x(:)))), return; end
    s = strtrim(num2str(x(1))); return
end
s = strtrim(char(string(x)));
if size(s,1) > 1, s = s(1,:); end
s = reshape(s, 1, []);
end
