function [T, S] = exportMTLContacts(coordRoot, outFile, varargin)
%EXPORTMTLCONTACTS  Census of medial-temporal depth contacts across subjects.
%
%   [T, S] = exportMTLContacts(coordRoot, outFile, ...)
%
%   Walks every subject subfolder under coordRoot (each holding a
%   coordinates.csv in the label,T1_x..MNI_z,pct1,region1,... FreeSurfer
%   format) and pulls out the contacts whose PRIMARY (largest) anatomical
%   assignment is one of five medial-temporal regions and is at least
%   PctThreshold of the contact:
%       AMY amygdala | FUS fusiform | HPC hippocampus |
%       PHG parahippocampal | ENT entorhinal
%
%   Selection is delegated to selectContactsByAnatomy (RequireTop = true by
%   default), so it is IDENTICAL to the iEEG pipeline's channel selection.
%   T1/MNI coordinates and the original (zero-padded) contact label are joined
%   back from each coordinates.csv.
%
%   Writes three sheets to outFile (.xlsx):
%       Coverage : one row per region -- how many PATIENTS have >=1 contact
%                  there, the total contact count, and % of patients
%       Summary  : one row per subject -- per-group counts and total, for
%                  EVERY subject found (including those with zero MTL contacts)
%       Contacts : one row per qualifying contact -- subject, contact, group,
%                  region, hemisphere, pct, T1_x/y/z, MNI_x/y/z, assignment
%   and sibling CSVs (_coverage.csv / _summary.csv / _contacts.csv).
%
%   NAME-VALUE OPTIONS (defaults)
%       'Targets'      {'AMY','FUS','HPC','PHG','ENT'}
%       'PctThreshold' 50       min % of the contact inside the region
%       'RequireTop'   true     region must be the contact's LARGEST assignment
%       'Hemisphere'   'both'   'both' | 'left' | 'right'
%       'CoordName'    'coordinates.csv'
%
%   Requires selectContactsByAnatomy on the path.
%
%   Example:
%       addpath('src/ieeg');
%       exportMTLContacts('D:\Data\eyetracking_data\dk_d3_T1-based', ...
%                         'D:\Data\eyetracking_data\dk_d3_T1-based\MTL_contacts_census.xlsx');
%
%   See also SELECTCONTACTSBYANATOMY

ip = inputParser;
ip.addParameter('Targets',      {'AMY','FUS','HPC','PHG','ENT'});
ip.addParameter('PctThreshold', 50,   @(x) isnumeric(x) && isscalar(x));
ip.addParameter('RequireTop',   true, @islogical);
ip.addParameter('Hemisphere',   'both');
ip.addParameter('CoordName',    'coordinates.csv');
ip.parse(varargin{:});
opt  = ip.Results;
grps = cellfun(@(x) upper(char(x)), opt.Targets, 'UniformOutput', false);

assert(~isempty(which('selectContactsByAnatomy')), ...
    ['selectContactsByAnatomy must be on the path -- addpath the repo ' ...
     'src/ieeg first.']);
assert(exist(coordRoot,'dir')==7, 'coordRoot not found: %s', coordRoot);

d    = dir(coordRoot);
subj = {d([d.isdir]).name};
subj = sort(subj(~ismember(subj, {'.','..'})));

varNames = {'subject','contact','group','region','hemisphere','pct', ...
            'T1_x','T1_y','T1_z','MNI_x','MNI_y','MNI_z','assignment'};
rows = cell(0, numel(varNames));
Sc   = zeros(numel(subj), numel(grps));   % per-subject group counts
kept = true(numel(subj), 1);

for s = 1:numel(subj)
    coordFile = fullfile(coordRoot, subj{s}, opt.CoordName);
    if exist(coordFile,'file') ~= 2
        warning('exportMTLContacts:noFile', '%s: no %s -- skipped', ...
            subj{s}, opt.CoordName);
        kept(s) = false;
        continue;
    end

    % Canonical selection -- same function the pipeline uses to pick channels.
    [~, Tsel] = selectContactsByAnatomy(coordFile, opt.Targets, ...
        'PctThreshold', opt.PctThreshold, 'RequireTop', opt.RequireTop, ...
        'Hemisphere', opt.Hemisphere, 'StripPadding', true, 'Verbose', false);

    % Raw table for the coordinate join. selectContactsByAnatomy strips
    % zero-padding from labels (D01 -> D1), so normalise the raw labels the
    % same way before matching.
    C          = readtable(coordFile);
    rawLabRaw  = cellstr(string(C.label));
    rawLabNorm = regexprep(rawLabRaw, '(?<=\D)0+(?=\d)', '');

    for r = 1:height(Tsel)
        lab = Tsel.label{r};  grp = Tsel.group{r};
        reg = Tsel.region{r}; pct = Tsel.pct(r);  asg = Tsel.assignment{r};

        j = find(strcmp(rawLabNorm, lab), 1);
        if isempty(j)
            contact = lab; t1 = [NaN NaN NaN]; mni = [NaN NaN NaN];
        else
            contact = rawLabRaw{j};
            t1  = [C.T1_x(j)  C.T1_y(j)  C.T1_z(j)];
            mni = [C.MNI_x(j) C.MNI_y(j) C.MNI_z(j)];
        end

        rows(end+1,:) = {subj{s}, contact, grp, reg, hemiOf(reg), pct, ...
            t1(1),t1(2),t1(3), mni(1),mni(2),mni(3), asg}; %#ok<AGROW>

        gi = find(strcmp(grps, grp), 1);
        if ~isempty(gi), Sc(s,gi) = Sc(s,gi) + 1; end
    end
end

T = cell2table(rows, 'VariableNames', varNames);

% Summary: one row per subject that had a coordinates.csv, zero-filled so
% subjects with no MTL coverage still appear.
Sc = Sc(kept, :);
S  = cell2table([subj(kept)', num2cell(Sc), num2cell(sum(Sc,2))], ...
    'VariableNames', [{'subject'}, grps, {'total'}]);

% Region coverage: how many subjects have at least one contact in each region.
nSub = height(S);
cov  = cell(numel(grps), 4);
for gi = 1:numel(grps)
    col = S.(grps{gi});
    cov(gi,:) = {grps{gi}, sum(col > 0), sum(col), ...
                 round(100*sum(col > 0)/max(nSub,1), 1)};
end
Cov = cell2table(cov, ...
    'VariableNames', {'region','patients','contacts','pct_patients'});

% ---- write ----
[p, n] = fileparts(outFile);
if ~isempty(p) && exist(p,'dir') ~= 7, mkdir(p); end
if exist(outFile,'file') == 2, delete(outFile); end   % avoid stale sheets
writetable(Cov, outFile, 'Sheet', 'Coverage');   % patients & contacts per region
writetable(S,   outFile, 'Sheet', 'Summary');    % per-subject counts
writetable(T,   outFile, 'Sheet', 'Contacts');   % per-contact detail
writetable(Cov, fullfile(p, [n '_coverage.csv']));
writetable(S,   fullfile(p, [n '_summary.csv']));
writetable(T,   fullfile(p, [n '_contacts.csv']));

fprintf('exportMTLContacts: %d contacts from %d subjects -> %s\n', ...
    height(T), height(S), outFile);
fprintf('  %-6s %8s %9s\n', 'region', 'patients', 'contacts');
for gi = 1:numel(grps)
    fprintf('  %-6s %8d %9d\n', grps{gi}, cov{gi,2}, cov{gi,3});
end
end

% -------------------------------------------------------------------------
function h = hemiOf(region)
r = lower(region);
if     startsWith(r,'left-')  || contains(r,'ctx-lh-'), h = 'L';
elseif startsWith(r,'right-') || contains(r,'ctx-rh-'), h = 'R';
else,  h = '?';
end
end
