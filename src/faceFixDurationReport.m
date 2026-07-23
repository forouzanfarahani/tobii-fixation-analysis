function R = faceFixDurationReport(faceDir, varargin)
%FACEFIXDURATIONREPORT  Fixation-duration distribution and the sample cost of a
%   duration/overlap gate, split by on-face vs non-face.
%
%   R = faceFixDurationReport(faceDir, ...)
%
%   Reads the categorized '<sub>_movie_block_B_movie_M_face.csv' files that the
%   cascade / pooled HGA analyses use (columns: dur_ms, on_face, ambiguous,
%   in_movie, in_movie_area), applies the SAME in-movie filter, and reports:
%     * the fixation-duration distribution overall and for face vs non-face, and
%     * for each candidate window W, the fraction of fixations SHORTER than W
%       (= contaminated by the next saccade, since a fixation lasts until the
%       next saccade) and the N surviving a "duration >= W" gate.
%
%   Why: an epoch-based coupling / TFR analysis locked to fixation onset needs a
%   clean post-fixation window. Fixations shorter than the window let the next
%   saccade+fixation into the epoch, and faces tend to be fixated longer than
%   non-faces, so the two conditions can differ in duration -- a confound. This
%   tells you how short your fixations run and how different faces are, so you
%   can pick a window, a gate, and whether to duration-match.
%
%   INPUT
%     faceDir : folder of '*_face.csv'  (default D:\Data\eyetracking_data\face_fix)
%
%   OPTIONS (defaults)
%     'Block'          2
%     'Movies'         [1 2 3]
%     'Subjects'       {}            {} = every subject found; else e.g. {'NY950','NY949'}
%     'Windows'        [250 400 500 750 1000]   candidate window lengths (ms)
%     'RequireInMovie' true          apply in_movie & in_movie_area (matches the cascade)
%     'AmbiguousMode'  'face'        'face' folds ambiguous into face (as in the pooled
%                                    run); 'strict' drops ambiguous from both conditions
%     'Plot'           true
%     'OutDir'         ''            if set, save the figure here
%
%   OUTPUT
%     R : struct with per-fixation dur/isFace/isNon/subj/movie, the window table,
%         and the medians.
%
%   EXAMPLE
%     R = faceFixDurationReport;                      % all subjects, block 2, m1-3
%     R = faceFixDurationReport('D:\Data\eyetracking_data\face_fix', ...
%             'Subjects', {'NY950'}, 'Windows', [300 500 750]);

if nargin < 1 || isempty(faceDir), faceDir = 'D:\Data\eyetracking_data\face_fix'; end
ip = inputParser;
ip.addParameter('Block', 2);
ip.addParameter('Movies', [1 2 3]);
ip.addParameter('Subjects', {});
ip.addParameter('Windows', [250 400 500 750 1000]);
ip.addParameter('RequireInMovie', true);
ip.addParameter('AmbiguousMode', 'face');
ip.addParameter('Plot', true);
ip.addParameter('OutDir', '');
ip.parse(varargin{:});
opt = ip.Results;
B = opt.Block;

files = dir(fullfile(faceDir, sprintf('*_movie_block_%d_movie_*_face.csv', B)));
assert(~isempty(files), 'No block-%d *_face.csv in %s', B, faceDir);
subsWant = cellstr(string(opt.Subjects));

dur = []; isFace = logical([]); isNon = logical([]); subj = {}; movie = [];
nFiles = 0;
for i = 1:numel(files)
    nm = files(i).name;
    tokM = regexp(nm, sprintf('movie_block_%d_movie_(\\d+)_face', B), 'tokens', 'once');
    if isempty(tokM), continue; end
    m = str2double(tokM{1});
    if ~ismember(m, opt.Movies), continue; end
    tokS = regexp(nm, '^(NY\d+)', 'tokens', 'once');
    sID = ''; if ~isempty(tokS), sID = tokS{1}; end
    if ~isempty(subsWant) && ~ismember(sID, subsWant), continue; end

    F = readtable(fullfile(files(i).folder, nm));
    vn = F.Properties.VariableNames;
    if ~ismember('dur_ms', vn) || ~ismember('on_face', vn)
        warning('faceFixDurationReport:cols', 'skipping %s (missing dur_ms/on_face)', nm); continue;
    end
    n = height(F);
    keep = true(n,1);
    if opt.RequireInMovie
        if ismember('in_movie', vn),      keep = keep & logical(F.in_movie);      end
        if ismember('in_movie_area', vn), keep = keep & logical(F.in_movie_area); end
    end
    onf = logical(F.on_face);
    amb = false(n,1); if ismember('ambiguous', vn), amb = logical(F.ambiguous); end
    switch lower(char(opt.AmbiguousMode))
        case 'face', fc = onf | amb;   nf = ~onf & ~amb;   % ambiguous -> face
        otherwise,   fc = onf & ~amb;  nf = ~onf & ~amb;   % strict: drop ambiguous
    end
    d = F.dur_ms;

    dur    = [dur;    d(keep)];        %#ok<AGROW>
    isFace = [isFace; fc(keep)];       %#ok<AGROW>
    isNon  = [isNon;  nf(keep)];       %#ok<AGROW>
    subj   = [subj;   repmat({sID}, sum(keep), 1)];  %#ok<AGROW>
    movie  = [movie;  repmat(m, sum(keep), 1)];      %#ok<AGROW>
    nFiles = nFiles + 1;
end
assert(~isempty(dur), 'No fixations matched (check faceDir / Subjects / Movies).');

durF = dur(isFace); durN = dur(isNon);

% ---- console report ------------------------------------------------------
fprintf('\n=== fixation duration (ms) | block %d | movies %s | %d files ===\n', ...
    B, mat2str(opt.Movies), nFiles);
fprintf('all in-movie : n=%5d  median %4.0f  IQR[%4.0f-%4.0f]  mean %4.0f\n', ...
    numel(dur), median(dur), pctl(dur,25), pctl(dur,75), mean(dur));
fprintf('  on-face    : n=%5d  median %4.0f  IQR[%4.0f-%4.0f]\n', ...
    numel(durF), median(durF), pctl(durF,25), pctl(durF,75));
fprintf('  non-face   : n=%5d  median %4.0f  IQR[%4.0f-%4.0f]\n', ...
    numel(durN), median(durN), pctl(durN,25), pctl(durN,75));
pRS = NaN; try, pRS = ranksum(durF, durN); catch, end
fprintf('  face-minus-non median = %+.0f ms', median(durF)-median(durN));
if ~isnan(pRS), fprintf('   (ranksum p = %.2g)', pRS); end
fprintf('\n');

W = opt.Windows(:);
tbl = table(W, ...
    arrayfun(@(w) 100*mean(dur  < w), W), ...
    arrayfun(@(w) 100*mean(durF < w), W), ...
    arrayfun(@(w) 100*mean(durN < w), W), ...
    arrayfun(@(w) sum(durF >= w), W), ...
    arrayfun(@(w) sum(durN >= w), W), ...
    'VariableNames', {'window_ms','pct_all_below','pct_face_below','pct_non_below', ...
                      'n_face_ge','n_non_ge'});
fprintf(['\nfraction SHORTER than each window (= next saccade inside the epoch),\n' ...
         'and the N surviving a duration>=window gate:\n']);
disp(tbl);

us = unique(subj);
fprintf('per-subject median duration (ms):\n');
for s = 1:numel(us)
    ms = strcmp(subj, us{s});
    fprintf('  %-7s n=%4d  all %4.0f | face %4.0f | non %4.0f\n', us{s}, sum(ms), ...
        median(dur(ms)), median(dur(ms & isFace)), median(dur(ms & isNon)));
end

% ---- figure --------------------------------------------------------------
if opt.Plot
    TEAL=[14 124 134]/255; GREY=[120 130 140]/255; MUT=[81 96 107]/255; AMB=[217 138 22]/255;
    fig = figure('Color','w','Position',[60 60 1180 470]);
    tl = tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');

    ax1 = nexttile(tl); hold(ax1,'on'); edges = 0:50:1500;
    histogram(ax1, durN, edges, 'Normalization','probability', 'FaceColor',GREY, 'EdgeColor','none', 'FaceAlpha',0.55);
    histogram(ax1, durF, edges, 'Normalization','probability', 'FaceColor',TEAL, 'EdgeColor','none', 'FaceAlpha',0.55);
    xline(ax1, median(durN), '--', 'Color',MUT,  'LineWidth',1.2, 'HandleVisibility','off');
    xline(ax1, median(durF), '--', 'Color',TEAL, 'LineWidth',1.4, 'HandleVisibility','off');
    for w = opt.Windows(:)', xline(ax1, w, ':', 'Color',AMB, 'LineWidth',1, 'HandleVisibility','off'); end
    xlabel(ax1,'fixation duration (ms)'); ylabel(ax1,'probability');
    legend(ax1, {'non-face','on-face'}, 'Box','off', 'Location','northeast');
    title(ax1,'duration distribution'); box(ax1,'off'); xlim(ax1,[0 1500]);

    ax2 = nexttile(tl); hold(ax2,'on'); Wg = 0:10:1500;
    plot(ax2, Wg, 100*arrayfun(@(w) mean(durN>=w), Wg), 'Color',GREY, 'LineWidth',1.9);
    plot(ax2, Wg, 100*arrayfun(@(w) mean(durF>=w), Wg), 'Color',TEAL, 'LineWidth',1.9);
    for w = opt.Windows(:)'
        xline(ax2, w, ':', 'Color',AMB, 'LineWidth',1, 'HandleVisibility','off');
        text(ax2, w, 3, sprintf(' %dms', w), 'Color',AMB, 'FontSize',8, 'Rotation',90, ...
            'VerticalAlignment','middle', 'HorizontalAlignment','left');
    end
    xlabel(ax2,'window length W (ms)'); ylabel(ax2,'% fixations with duration \geq W  (usable)');
    legend(ax2, {'non-face','on-face'}, 'Box','off', 'Location','northeast');
    title(ax2,'sample retained vs analysis window'); box(ax2,'off'); xlim(ax2,[0 1500]); ylim(ax2,[0 100]);

    title(tl, sprintf('Fixation duration — block %d: %d fixations (%d face / %d non)', ...
        B, numel(dur), numel(durF), numel(durN)), 'Interpreter','none');
    if ~isempty(opt.OutDir)
        if ~exist(opt.OutDir,'dir'), mkdir(opt.OutDir); end
        exportgraphics(fig, fullfile(opt.OutDir, sprintf('fix_duration_report_b%d.png', B)), 'Resolution',170);
    end
end

R = struct('dur',dur, 'isFace',isFace, 'isNon',isNon, 'subj',{subj}, 'movie',movie, ...
           'medianAll',median(dur), 'medianFace',median(durF), 'medianNon',median(durN), ...
           'table',tbl, 'block',B, 'windows',opt.Windows);
end

% =========================================================================
function v = pctl(x, p)
% percentile without the Statistics Toolbox (linear interp on sorted data)
x = sort(x(:)); n = numel(x);
if n == 0, v = NaN; return; end
if n == 1, v = x(1); return; end
v = interp1((0.5:n-0.5)/n, x, p/100, 'linear', 'extrap');
end
