%% Face-fixation counts per participant per movie
%
%  Reads every movie's face-categorization output (_face.csv) in faceDir and
%  tabulates, per participant x movie: number of on-face, non-face, and
%  ambiguous fixations (plus totals and proportion on-face among non-ambiguous).
%
%  Outputs:
%    - face_fixation_counts.csv  (one row per participant x movie, + per-subject
%      and grand totals)
%    - one bar figure per participant showing the on/non/ambiguous split by movie
%
%  Proportion on-face is computed among NON-ambiguous fixations (on / (on+non)),
%  matching how the HGA/theta contrasts use the data.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
faceDir = 'D:\Data\eyetracking_data\face_fix';   % where the *_face.csv files live
outDir  = 'D:\Data\eyetracking_data\face_counts';

%% Find files ---------------------------------------------------------------
files = dir(fullfile(faceDir, '*_face.csv'));
assert(~isempty(files), 'No *_face.csv files in %s', faceDir);

sub = strings(numel(files),1); blk = nan(numel(files),1); mov = nan(numel(files),1);
for i = 1:numel(files)
    tok = regexp(files(i).name, '^(.*)_movie_block_(\d+)_movie_(\d+)_face\.csv$', 'tokens','once');
    if ~isempty(tok), sub(i)=tok{1}; blk(i)=str2double(tok{2}); mov(i)=str2double(tok{3}); end
end
valid = sub ~= "";
files = files(valid); sub = sub(valid); blk = blk(valid); mov = mov(valid);

%% Count per file -----------------------------------------------------------
rows = table();
for i = 1:numel(files)
    F = readtable(fullfile(files(i).folder, files(i).name));
    onF = logical(F.on_face); amb = logical(F.ambiguous);
    nOn  = sum(onF & ~amb);
    nNon = sum(~onF & ~amb);
    nAmb = sum(amb);
    nTot = height(F);
    propOn = nOn / max(nOn + nNon, 1);          % among non-ambiguous
    rows = [rows; table(sub(i), blk(i), mov(i), nOn, nNon, nAmb, nTot, propOn, ...
        'VariableNames', {'subID','block','movie','on_face','non_face','ambiguous','total','prop_on_face'})]; %#ok<AGROW>
end
rows = sortrows(rows, {'subID','block','movie'});

%% Per-subject and grand totals --------------------------------------------
subs = unique(rows.subID, 'stable');
summaryRows = table();
for s = 1:numel(subs)
    r = rows(rows.subID == subs(s), :);
    summaryRows = [summaryRows; table(subs(s), NaN, NaN, sum(r.on_face), sum(r.non_face), ...
        sum(r.ambiguous), sum(r.total), sum(r.on_face)/max(sum(r.on_face)+sum(r.non_face),1), ...
        'VariableNames', rows.Properties.VariableNames)]; %#ok<AGROW>
    summaryRows.subID(end) = subs(s) + " (ALL)";
end
grand = table("GRAND TOTAL", NaN, NaN, sum(rows.on_face), sum(rows.non_face), ...
    sum(rows.ambiguous), sum(rows.total), sum(rows.on_face)/max(sum(rows.on_face)+sum(rows.non_face),1), ...
    'VariableNames', rows.Properties.VariableNames);

outTbl = [rows; summaryRows; grand];

%% Write CSV ----------------------------------------------------------------
if ~exist(outDir,'dir'), mkdir(outDir); end
csvPath = fullfile(outDir, 'face_fixation_counts.csv');
writetable(outTbl, csvPath);
fprintf('Wrote %s (%d participant, %d file rows)\n', csvPath, numel(subs), height(rows));

%% Per-participant figures --------------------------------------------------
for s = 1:numel(subs)
    r = rows(rows.subID == subs(s), :);
    lbls = arrayfun(@(b,m) sprintf('b%d m%d', b, m), r.block, r.movie, 'uni', 0);
    fh = figure('Color','w','Position',[80 80 max(700,90*height(r)) 420], ...
        'Name', sprintf('%s face counts', subs(s)));
    bar(categorical(lbls, lbls), [r.on_face r.non_face r.ambiguous], 'stacked');
    legend({'on-face','non-face','ambiguous'}, 'Location','eastoutside');
    ylabel('fixation count'); xlabel('movie');
    title(sprintf('%s — fixations per movie (on-face / non-face / ambiguous)', subs(s)), ...
        'Interpreter','none');
    box off;
    png = fullfile(outDir, sprintf('%s_face_counts.png', subs(s)));
    try, exportgraphics(fh, png, 'Resolution',150); catch, print(fh, png, '-dpng'); end
    close(fh);
end
fprintf('Done. CSV + per-participant figures in %s\n', outDir);
