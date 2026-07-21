function [sel, T] = selectContactsByAnatomy(coordFile, targets, varargin)
%SELECTCONTACTSBYANATOMY  Pick iEEG contacts by anatomical label, not by shank.
%
%   [sel, T] = selectContactsByAnatomy(coordFile, targets, ...)
%
%   Contacts on one shank sit in DIFFERENT structures. On NY961 shank B runs
%   hippocampus (B1-B4), ventricle (B5), white matter (B6-B13), then middle
%   temporal cortex (B14). Selecting by shank letter mixes all of those.
%   This function selects by what each contact is actually in.
%
%   INPUTS
%     coordFile : path to coordinates.xlsx / .csv for one subject
%     targets   : region group name, or cellstr of them. Built-in groups:
%                   'HPC'  hippocampus
%                   'AMY'  amygdala
%                   'PHG'  parahippocampal
%                   'ENT'  entorhinal
%                   'FUS'  fusiform
%                   'MTL'  all five above
%                 Or pass explicit FreeSurfer LUT names, e.g.
%                 {'Right-Hippocampus'}.
%
%   NAME-VALUE OPTIONS (defaults)
%     'PctThreshold'  50      minimum % of the contact inside the region
%     'RequireTop'    true    the region must be the contact's LARGEST
%                             assignment, not just present above threshold.
%                             Set false to keep partial-volume contacts.
%     'Hemisphere'    'both'  'both' | 'left' | 'right'
%     'StripPadding'  true    'B03' in the anatomy file -> 'B3' to match EDF
%                             channel labels
%     'Verbose'       true
%
%   OUTPUTS
%     sel : cellstr of contact labels, EDF-style (padding stripped)
%     T   : table with label, group, region, pct, and the full assignment
%           string, one row per selected contact. Keep this and save it with
%           your results so every figure can state what the contact was in.
%
%   NOTE ON RE-REFERENCING ORDER
%   Anatomical labels describe RAW contacts. ieeg_reref renames channels
%   ('B3' -> 'B3_lap' for laplacian, 'B3-B4' for bipolar). Call this function
%   on the RAW labels, then use matchRerefLabels to carry the selection
%   through re-referencing.
%
%   See also MATCHREREFLABELS, COMPUTEHGA

p = inputParser;
p.addParameter('PctThreshold', 50,     @(x) isnumeric(x) && isscalar(x));
p.addParameter('RequireTop',   true,   @islogical);
p.addParameter('Hemisphere',   'both', @(x) ischar(x) || isstring(x));
p.addParameter('StripPadding', true,   @islogical);
p.addParameter('Verbose',      true,   @islogical);
p.parse(varargin{:});
opt = p.Results;
hemi = lower(char(opt.Hemisphere));

% ---- region groups (FreeSurfer LUT names) ----------------------------
G = struct( ...
    'HPC', {{'Right-Hippocampus','Left-Hippocampus'}}, ...
    'AMY', {{'Right-Amygdala','Left-Amygdala'}}, ...
    'PHG', {{'ctx-rh-parahippocampal','ctx-lh-parahippocampal'}}, ...
    'ENT', {{'ctx-rh-entorhinal','ctx-lh-entorhinal'}}, ...
    'FUS', {{'ctx-rh-fusiform','ctx-lh-fusiform'}});

if ischar(targets) || isstring(targets), targets = cellstr(targets); end
wantNames = {}; wantGroup = {};
for k = 1:numel(targets)
    tk = char(targets{k});
    if strcmpi(tk, 'MTL')
        f = fieldnames(G);
        for i = 1:numel(f)
            wantNames = [wantNames, G.(f{i})];             %#ok<AGROW>
            wantGroup = [wantGroup, repmat(f(i), 1, numel(G.(f{i})))]; %#ok<AGROW>
        end
    elseif isfield(G, upper(tk))
        wantNames = [wantNames, G.(upper(tk))];            %#ok<AGROW>
        wantGroup = [wantGroup, repmat({upper(tk)}, 1, numel(G.(upper(tk))))]; %#ok<AGROW>
    else
        wantNames = [wantNames, {tk}];                     %#ok<AGROW>
        wantGroup = [wantGroup, {tk}];                     %#ok<AGROW>
    end
end
wantLower = lower(wantNames);

% ---- read the coordinate table ---------------------------------------
C = readAnatTable(coordFile);
vn = C.Properties.VariableNames;

if ismember('labels', vn),      labCol = 'labels';
elseif ismember('label', vn),   labCol = 'label';
else, error('selectContactsByAnatomy:noLabel', ...
        'No "labels" or "label" column in %s', coordFile);
end

pairs = findAreaPairs(vn);
if isempty(pairs)
    error('selectContactsByAnatomy:noPairs', ...
        'No percentage/region column pairs found in %s', coordFile);
end
if opt.Verbose
    fprintf('Anatomy table: %d contacts, %d area pair(s)\n', height(C), numel(pairs));
end

% ---- are percentages stored as fractions (0-1) or percent (0-100)? -------
% Decide ONCE for the whole table. Doing it per contact is fragile: a file
% storing real percentages where one contact happens to max below 1 would be
% silently multiplied by 100.
allPct = [];
for r = 1:height(C)
    for a = 1:numel(pairs)
        pv = getNum(C.(pairs{a}{1})(r));
        if isscalar(pv) && ~isnan(pv), allPct(end+1) = pv; end %#ok<AGROW>
    end
end
if isempty(allPct)
    error('selectContactsByAnatomy:noPct', ...
        'No parseable percentage values in %s', coordFile);
end
pctScale = 1;
if max(allPct) <= 1.0001
    pctScale = 100;                      % stored as fractions
end
if opt.Verbose && pctScale == 100
    fprintf('  percentages stored as fractions (max %.3f), scaling by 100\n', max(allPct));
end

% ---- score every contact ---------------------------------------------
n = height(C);
rows = struct('label',{},'group',{},'region',{},'pct',{},'assignment',{});
for r = 1:n
    lab = getStr(C.(labCol)(r));
    if isempty(lab) || strcmpi(lab, 'NaN'), continue; end

    % collect all (region, pct) assignments for this contact
    regs = {}; pcts = [];
    for a = 1:numel(pairs)
        pv = getNum(C.(pairs{a}{1})(r));
        rv = getStr(C.(pairs{a}{2})(r));
        % getNum/getStr are guaranteed scalar/char-row, but guard anyway:
        % a malformed cell can otherwise make these non-scalar and break ||.
        if ~isscalar(pv) || isnan(pv), continue; end
        if isempty(rv) || strcmpi(rv, 'NaN') || strcmpi(rv, ''), continue; end
        regs{end+1} = rv; pcts(end+1) = pv; %#ok<AGROW>
    end
    if isempty(regs), continue; end

    pcts = pcts * pctScale;
    [pcts, ord] = sort(pcts, 'descend'); regs = regs(ord);

    % human-readable full assignment, for the report table
    parts = arrayfun(@(i) sprintf('%s %.0f%%', regs{i}, pcts(i)), ...
        1:numel(regs), 'UniformOutput', false);
    assignment = strjoin(parts, ' + ');

    % test each requested region against this contact
    for i = 1:numel(regs)
        hit = find(strcmpi(regs{i}, wantLower), 1);
        if isempty(hit), continue; end
        if pcts(i) < opt.PctThreshold, continue; end
        if opt.RequireTop && i ~= 1, continue; end
        if ~hemiOK(regs{i}, hemi), continue; end
        rows(end+1) = struct('label', lab, 'group', wantGroup{hit}, ...
            'region', regs{i}, 'pct', pcts(i), 'assignment', assignment); %#ok<AGROW>
        break                                     % one row per contact
    end
end

if isempty(rows)
    warning('selectContactsByAnatomy:empty', ...
        'No contacts matched (threshold %.0f%%, requireTop=%d, hemi=%s).', ...
        opt.PctThreshold, opt.RequireTop, hemi);
    sel = {}; T = table();
    return
end

T = struct2table(rows);
if opt.StripPadding
    T.label = regexprep(T.label, '(?<=\D)0+(?=\d)', '');   % B03 -> B3
end
T = sortrows(T, {'group','label'});
sel = T.label(:)';

if opt.Verbose
    fprintf('Selected %d contact(s) at >=%.0f%%%s:\n', height(T), ...
        opt.PctThreshold, ternaryStr(opt.RequireTop,' (top assignment only)',''));
    g = unique(T.group, 'stable');
    for i = 1:numel(g)
        m = strcmp(T.group, g{i});
        fprintf('  %-4s %s\n', g{i}, strjoin(T.label(m)', ' '));
    end
end
end

% =========================================================================
function C = readAnatTable(f)
% coordinates.xlsx from this pipeline is strict OOXML; readtable handles it
% on most MATLAB versions, but fall back to a CSV sibling if it does not.
[~,~,ext] = fileparts(f);
if strcmpi(ext, '.csv')
    C = readtable(f);
    return
end
try
    C = readtable(f);
catch ME
    alt = regexprep(f, '\.xlsx?$', '.csv');
    if exist(alt, 'file') == 2
        warning('selectContactsByAnatomy:xlsxFallback', ...
            'readtable failed on %s (%s). Using %s instead.', f, ME.message, alt);
        C = readtable(alt);
    else
        rethrow(ME)
    end
end
end

% =========================================================================
function pairs = findAreaPairs(vn)
% Two conventions in the wild:
%   server: AR_Percentage/T1_AnatomicalRegion, then AR_7/AR_8, AR_9/AR_10, ...
%           (odd = percentage, next even = region name)
%   local : pct1/region1, pct2/region2, ...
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
    if ismember(rc, vn)
        pairs{end+1} = {sprintf('pct%d',nn), rc}; %#ok<AGROW>
    end
end
end

% =========================================================================
function v = getNum(x)
% Always returns a SCALAR double (NaN if unparseable). Table columns arrive
% as numeric, cell-of-char, or string depending on how readtable typed them,
% and a cell holding something like '0.48 (52%)' would otherwise parse to a
% vector and break the scalar logical tests at the call site.
v = NaN;
if isempty(x), return; end
if iscell(x), if isempty(x{1}), return; end, x = x{1}; end
if isnumeric(x) || islogical(x)
    x = double(x(:));
    if isempty(x), return; end
    v = x(1);
    return
end
s = char(string(x));
m = regexp(s, '[-+]?\d*\.?\d+([eE][-+]?\d+)?', 'match', 'once');
if isempty(m), return; end
v = str2double(m);
if isempty(v) || numel(v) ~= 1, v = NaN; end
end

function s = getStr(x)
% Always returns a char ROW vector (possibly empty).
s = '';
if isempty(x), return; end
if iscell(x), if isempty(x{1}), return; end, x = x{1}; end
if isnumeric(x) || islogical(x)
    if all(isnan(double(x(:)))), return; end
    s = strtrim(num2str(x(1)));
    return
end
s = strtrim(char(string(x)));
if size(s,1) > 1, s = s(1,:); end
s = reshape(s, 1, []);
end

function ok = hemiOK(region, hemi)
switch hemi
    case 'left'
        ok = startsWith(region,'Left-') || contains(region,'ctx-lh-');
    case 'right'
        ok = startsWith(region,'Right-') || contains(region,'ctx-rh-');
    otherwise
        ok = true;
end
end

function s = ternaryStr(c,a,b), if c, s=a; else, s=b; end, end
