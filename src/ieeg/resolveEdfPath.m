function [edfPath, info] = resolveEdfPath(subID, block, varargin)
%RESOLVEEDFPATH  Find the EDF for one subject/block, or fail loudly.
%
%   edfPath = resolveEdfPath(subID, block, 'TaskDir', taskDir)
%   [edfPath, info] = resolveEdfPath(...)
%
%   WHY THIS EXISTS. The old inline resolver built one expected name,
%   sprintf('%s_FilmFest_Block%d.EDF', subID, block), and when that missed it
%   fell back to dir(taskDir,'**','*.EDF') and took hits(1) -- whichever file
%   the OS listed first. Every downstream step still runs to completion on the
%   wrong file. A survey of the eight analysed subjects on the share found
%   five separate ways that name is wrong:
%
%     combined blocks   NY960_FilmFest_BLOCK1&2.EDF   (one file, two blocks)
%     wrong folder      NY946, NY956 and NY960 keep the combined file in
%                       ...BLOCK1-ECoG and leave ...BLOCK2-ECoG EMPTY, so a
%                       taskDir-only search finds nothing at all for block 2
%     other keyword     NY931_FilmFest_Part3.EDF      ('Part', not 'Block')
%     decimated copies  <name>_512.EDF sits beside most full-rate files
%     archived copies   byte-identical duplicates in subfolders, e.g.
%                       NY961 ...Block1-ECoG\LFP\ and NY954 ...\bak\
%     placeholders      144-166 byte stubs with real-looking names, e.g.
%                       NY954_FilmFest_Block1.EDF and every EDF in
%                       NY956_FilmFest_BLOCK1&2&3_Run2-ECoG
%
%   This function never guesses silently. It resolves in two stages:
%
%   1. MANIFEST (authoritative). subjects.csv at the repo root, columns
%        sub_id, block, task_dir, edf_file, fs_hz, movies, notes
%      A matching row wins outright. task_dir may be blank, in which case
%      the 'TaskDir' argument is used. Subject-specific irregularities belong
%      here, not in commented-out lines in the analysis script. task_dir
%      may be a bare FOLDER NAME, which is resolved against the tasks root
%      that TaskDir sits in -- that keeps the manifest portable between
%      the Windows UNC share and the mac /Volumes mount.
%
%   2. PATTERN SEARCH (fallback, and how the manifest gets built the first
%      time). Every *.edf under taskDir is listed case-insensitively; if none
%      names the requested block the search widens to the sibling *FilmFest*
%      folders under the same tasks root. Placeholder-sized files are dropped,
%      block tokens are parsed and combined forms expanded ('BLOCK1&2' -> [1 2],
%      'Part3' -> 3, 'block_1_and_2' -> [1 2]), and the full-rate file is
%      preferred over a _512 copy. Exactly one survivor is returned. Two
%      survivors where one is an exact single-block match return that one WITH
%      A WARNING; anything else errors listing what it saw.
%
%   WHY PREFER THE FULL-RATE FILE. The Natus triggers are in 2048 Hz samples,
%   so the pipeline opens the native recording and decimates in code
%   (ieeg_common's 'TargetFs'). Opening the on-drive 512 Hz copy instead would
%   put the triggers and the data on two different clocks. Where only a
%   decimated copy exists -- NY954 block 3 is the one such case found -- it is
%   returned with a warning and info.fsHz set, so the caller's sample-rate
%   guard can fire.
%
%   NAME-VALUE OPTIONS (defaults)
%     'TaskDir'    ''         folder to search when the manifest has no row
%     'SearchRoot' ''         where to widen to ('' = parent of TaskDir)
%     'Manifest'   ''         path to subjects.csv ('' = <repo>/subjects.csv)
%     'PreferFs'   'native'   'native' prefers the untagged full-rate file;
%                             'any' disables the preference
%     'MinBytes'   1e6        smaller files are treated as placeholders
%     'Verbose'    true       print which file was chosen and why
%
%   OUTPUT info
%     .source      'manifest' | 'pattern'
%     .blocks      block numbers this file is believed to contain
%     .fsHz        sample rate the FILENAME advertises: NaN for an untagged
%                  full-rate file, 512 for a _512 copy, or the manifest value
%     .movies      movie numbers from the manifest ([] if unknown)
%     .notes       manifest notes ('' if none)
%     .candidates  every EDF considered, before any filtering
%     .scope       folder(s) actually searched
%
%   See also IEEG_COMMON, UNFOLD_CASCADE_FACE.

ip = inputParser;
ip.addParameter('TaskDir',    '');
ip.addParameter('SearchRoot', '');
ip.addParameter('Manifest',   '');
ip.addParameter('PreferFs',   'native');
ip.addParameter('MinBytes',   1e6);
ip.addParameter('Verbose',    true);
ip.parse(varargin{:});
opt = ip.Results;

info = struct('source','', 'blocks',[], 'fsHz',NaN, 'movies',[], ...
              'notes','', 'candidates',{{}}, 'scope',{{}});

%% ---- 1. manifest ---------------------------------------------------------
manifestFile = opt.Manifest;
if isempty(manifestFile)
    here = fileparts(mfilename('fullpath'));          % <repo>/src/ieeg
    manifestFile = fullfile(here, '..', '..', 'subjects.csv');
end

if exist(manifestFile, 'file') == 2
    T = readtable(manifestFile, 'TextType','string', 'Delimiter',',');
    need    = {'sub_id','block','edf_file'};
    missing = need(~ismember(need, T.Properties.VariableNames));
    assert(isempty(missing), 'resolveEdfPath:badManifest', ...
        '%s is missing column(s): %s', manifestFile, strjoin(missing, ', '));

    hit = strcmpi(strtrim(T.sub_id), subID) & double(T.block) == block;
    assert(sum(hit) <= 1, 'resolveEdfPath:manifestDuplicate', ...
        '%s has %d rows for %s block %d; there must be at most one.', ...
        manifestFile, sum(hit), subID, block);

    if any(hit)
        r       = T(hit,:);
        dirPart = opt.TaskDir;
        if ismember('task_dir', T.Properties.VariableNames)
            td = cellText(r.task_dir);
            if ~isempty(td) && ~strcmp(td,'-')
                if isAbsPath(td)
                    dirPart = td;
                else
                    % A bare folder NAME resolves against the tasks root
                    % TaskDir sits in, so the manifest stays portable
                    % between the Windows UNC share and the mac /Volumes
                    % mount. Only an absolute path is taken verbatim.
                    assert(~isempty(opt.TaskDir), 'resolveEdfPath:noDir', ...
                        ['%s gives a relative task_dir for %s block %d ' ...
                         'but no TaskDir was passed to resolve it ' ...
                         'against.'], manifestFile, subID, block);
                    dirPart = fullfile(fileparts(opt.TaskDir), td);
                end
            end
        end
        edfPath = cellText(r.edf_file);
        assert(~isempty(edfPath), 'resolveEdfPath:noEdfFile', ...
            '%s has a row for %s block %d but its edf_file cell is empty.', ...
            manifestFile, subID, block);
        if isempty(fileparts(edfPath))          % bare filename -> join
            assert(~isempty(dirPart), 'resolveEdfPath:noDir', ...
                ['%s row for %s block %d gives a bare filename but no ' ...
                 'task_dir, and no TaskDir was passed.'], ...
                manifestFile, subID, block);
            edfPath = fullfile(dirPart, edfPath);
        end
        assert(exist(edfPath,'file') == 2, 'resolveEdfPath:manifestFileMissing', ...
            ['%s says %s block %d is at\n    %s\nbut that file does not ' ...
             'exist. Fix the manifest rather than the script.'], ...
            manifestFile, subID, block, edfPath);

        info.source = 'manifest';
        info.blocks = blocksOfName(edfPath);
        info.fsHz   = rateOfName(edfPath);
        if ismember('fs_hz', T.Properties.VariableNames) && ~isnan(cellNum(r.fs_hz))
            info.fsHz = cellNum(r.fs_hz);
        end
        if ismember('movies', T.Properties.VariableNames), info.movies = str2num(cellText(r.movies)); end %#ok<ST2NM>
        if ismember('notes',  T.Properties.VariableNames), info.notes  = cellText(r.notes);    end
        if opt.Verbose
            fprintf('EDF (manifest): %s\n', edfPath);
        end
        return
    end
end

%% ---- 2. pattern search ---------------------------------------------------
assert(~isempty(opt.TaskDir), 'resolveEdfPath:noTaskDir', ...
    ['No manifest row for %s block %d and no TaskDir to search. Add a row ' ...
     'to %s.'], subID, block, manifestFile);

% 2a. the block's own task folder.
F          = listEdf(opt.TaskDir);
info.scope = {opt.TaskDir};

% 2b. Widen to the sibling FilmFest folders. NY946/NY956/NY960 keep one
% Block1&2 recording in ...BLOCK1-ECoG and leave ...BLOCK2-ECoG empty, so for
% block 2 the folder that "belongs" to the block contains nothing. Only widen
% when 2a found no file naming this block, so a file sitting in its own folder
% always wins over a combined recording elsewhere.
if ~any(namesBlock(F, block))
    root = opt.SearchRoot;
    if isempty(root), root = fileparts(opt.TaskDir); end
    sib = dir(root);
    sib = sib([sib.isdir] & ~startsWith({sib.name},'.'));
    sib = sib(contains({sib.name}, 'Film', 'IgnoreCase', true));
    for k = 1:numel(sib)
        p = fullfile(root, sib(k).name);
        if strcmpi(p, opt.TaskDir), continue; end
        F = [F, listEdf(p)];  %#ok<AGROW>
        info.scope{end+1} = p;
    end
end

% dir(fullfile(p,'**','*')) lists p's own files twice when p has a subfolder,
% which made a lone file look like two ambiguous candidates. Dedupe by path.
if ~isempty(F)
    [~, iu] = unique(lower({F.path}), 'stable');
    F = F(iu);
end

info.candidates = {F.path};
assert(~isempty(F), 'resolveEdfPath:noEdf', ...
    'No .edf file found in:\n%s', listOf(info.scope));

% Drop placeholders. These are 144-166 byte files with entirely plausible
% names; an EDF header alone is 256 bytes, so nothing real is near the cut.
isStub = [F.bytes] < opt.MinBytes;
stubs  = F(isStub);
F      = F(~isStub);
assert(~isempty(F), 'resolveEdfPath:allStubs', ...
    ['Every EDF found for %s block %d is smaller than %g bytes, i.e. a ' ...
     'placeholder rather than a recording:\n%s'], ...
    subID, block, opt.MinBytes, listSized(stubs));

% Keep the files whose name claims this block.
keep = namesBlock(F, block);
if ~any(keep)
    error('resolveEdfPath:blockNotFound', ...
        ['No EDF names block %d for %s. Searched:\n%s\nFound (excluding ' ...
         '%d placeholder(s)):\n%s\nAdd a row to %s naming the right file.'], ...
        block, subID, listOf(info.scope), numel(stubs), listSized(F), manifestFile);
end
F = F(keep);

% Prefer the full-rate file over a _512 copy.
if strcmpi(opt.PreferFs, 'native') && numel(F) > 1
    native = isnan([F.rate]);
    if any(native)
        F = F(native);
    end
end
if all(~isnan([F.rate]))
    warning('resolveEdfPath:decimatedOnly', ...
        ['Only a decimated copy of %s block %d exists (%s, %g Hz by its ' ...
         'name). The triggers are in native-rate samples -- check the ' ...
         'sample-rate guard before trusting the latencies.'], ...
        subID, block, F(1).name, F(1).rate);
end

% Prefer the copy sitting in the task folder itself. NY961 keeps a
% byte-identical duplicate in LFP\ and NY954 one in bak\; those are
% archives, and the canonical recording is the one at the top level.
if numel(F) > 1 && any([F.depth] == 0)
    F = F([F.depth] == 0);
end

% Pick exactly one.
if numel(F) == 1
    pick = 1;
else
    exact = arrayfun(@(f) isequal(f.blocks(:).', block), F);
    if sum(exact) == 1
        pick   = find(exact);
        others = F(~exact);
        warning('resolveEdfPath:multipleMatches', ...
            ['%d EDFs name block %d for %s. Using the single-block file\n' ...
             '    %s\nbut these also match:\n%s' ...
             'If that is the wrong choice, add a row to %s.'], ...
            numel(F), block, subID, F(pick).path, listSized(others), manifestFile);
    else
        error('resolveEdfPath:ambiguous', ...
            ['%d EDFs name block %d for %s and there is no single exact ' ...
             'match, so there is no safe default:\n%s' ...
             'Add a row to %s naming the one to use.'], ...
            numel(F), block, subID, listSized(F), manifestFile);
    end
end

edfPath     = F(pick).path;
info.source = 'pattern';
info.blocks = F(pick).blocks;
info.fsHz   = F(pick).rate;
if opt.Verbose
    fprintf('EDF (pattern): %s\n   block(s) %s, %.2f GB\n', ...
        edfPath, mat2str(info.blocks), F(pick).bytes/2^30);
end
end

% =========================================================================
function F = listEdf(root)
%LISTEDF  Every *.edf under root, with its parsed block set and rate tag.
F = struct('path',{}, 'name',{}, 'bytes',{}, 'blocks',{}, 'rate',{}, 'depth',{});
if isempty(root) || exist(root,'dir') ~= 7, return; end
d = dir(fullfile(root, '**', '*'));
if isempty(d), return; end
d = d(~[d.isdir]);
if isempty(d), return; end
d = d(~cellfun(@isempty, regexpi({d.name}, '\.edf$', 'once')));
for k = 1:numel(d)
    rel = erase(d(k).folder, root);
    F(end+1) = struct('path',   fullfile(d(k).folder, d(k).name), ...
                      'name',   d(k).name, ...
                      'bytes',  d(k).bytes, ...
                      'blocks', blocksOfName(d(k).name), ...
                      'rate',   rateOfName(d(k).name), ...
                      'depth',  sum(rel == filesep | rel == '/')); %#ok<AGROW>
end
end

% =========================================================================
function tf = namesBlock(F, block)
%NAMESBLOCK  Logical index of files whose name claims to contain BLOCK.
if isempty(F), tf = false(1,0); return; end
tf = arrayfun(@(f) ~isempty(f.blocks) && ismember(block, f.blocks), F);
end

% =========================================================================
function r = rateOfName(name)
%RATEOFNAME  Sample rate a filename advertises as a trailing _<digits> tag.
%   NaN means untagged, i.e. the full-rate recording. Three digits minimum so
%   a block token like 'block_1_and_2' can never be read as a rate.
[~, stem] = fileparts(name);
tok = regexp(stem, '_(\d{3,})$', 'tokens', 'once');
if isempty(tok), r = NaN; else, r = str2double(tok{1}); end
end

% =========================================================================
function b = blocksOfName(name)
%BLOCKSOFNAME  Block numbers named in a filename. 'BLOCK1&2' -> [1 2].
%   The rate tag is stripped first, so NY931_FilmFest_BLOCK1_512 is block 1
%   and not blocks [1 512].
[~, stem] = fileparts(name);
stem = regexprep(stem, '_\d{3,}$', '');
tok  = regexpi(stem, '(?:block|part)[\s_\-]*(\d+(?:\s*(?:&|and|\+|,|_)\s*\d+)*)', ...
               'tokens', 'once');
if isempty(tok)
    b = [];
    return
end
nums = regexp(tok{1}, '\d+', 'match');
b    = unique(cellfun(@str2double, nums));
end

% =========================================================================
function tf = isAbsPath(p)
%ISABSPATH  True for C:\..., \\server\... or /... . Everything else is
%   relative and gets joined to the tasks root.
tf = ~isempty(regexp(p, '^([A-Za-z]:[\\/]|[\\/][\\/]|/)', 'once'));
end

% =========================================================================
function s = listOf(c)
s = sprintf('    %s\n', c{:});
end

% =========================================================================
function s = listSized(F)
if isempty(F), s = '    (none)\n'; return; end
s = '';
for k = 1:numel(F)
    if isnan(F(k).rate), tag = 'full rate';
    else,                tag = sprintf('%g Hz copy', F(k).rate);
    end
    if isfield(F,'depth') && F(k).depth > 0
        [~, sub] = fileparts(fileparts(F(k).path));
        tag = sprintf('%s, in %s%s', tag, sub, filesep);
    end
    s = [s sprintf('    %-46s %9.2f GB  blocks %-8s %s\n', ...
        F(k).name, F(k).bytes/2^30, mat2str(F(k).blocks), tag)]; %#ok<AGROW>
end
end

function s = cellText(v)
%CELLTEXT  One manifest cell as a trimmed char row, empty cells included.
%   readtable turns an empty CSV field in a text column into <missing>, and
%   char(<missing>) errors outright. Every column except sub_id, block and
%   edf_file is optional, so a blank cell has to read back as ''. A lone '-'
%   is also treated as blank so the CSV can stay readable in a spreadsheet.
v = string(v);
if isempty(v) || ismissing(v(1))
    s = '';
else
    s = char(strtrim(v(1)));
end
if strcmp(s, '-'), s = ''; end
end

function x = cellNum(v)
%CELLNUM  One manifest cell as a scalar double, blank or unparsable -> NaN.
%   fs_hz reads back as a double column while every cell is numeric or blank,
%   but one stray annotation ('512 Hz') flips the whole column to text, so
%   both cases have to work.
if isnumeric(v)
    x = double(v);
else
    x = str2double(cellText(v));
end
if isempty(x), x = NaN; end
x = x(1);
end
