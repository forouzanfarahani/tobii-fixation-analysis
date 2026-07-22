function R = faceSizeReport(fixDir, annoDir, logDir, varargin)
%FACESIZEREPORT  Face-size distribution and the sample cost of a small-face filter.
%
%   R = faceSizeReport(fixDir, annoDir, logDir, ...)
%
%   For every '<stem>_movie_block_B_movie_M_fix.mat' in fixDir (default block
%   B = 2, the blocks with segmented faces), this labels each fixation
%   on-face / non-face against that movie's VIA annotation
%   (annoDir\face_block_B_movie_M_annotations.csv), using the SAME geometry as
%   categorizeFixationsFace (movie drawn centered at native size -> screen is
%   a translation, scale = 1; on-face = gaze inside any box grown by Margin),
%   records the size (min side, screen px) of the nearest face, and reports:
%     * the distribution of face sizes -- all annotated boxes vs the faces
%       actually fixated, and
%     * how many on-face fixations you would drop at each candidate
%       MinFaceSizePx threshold (the sample cost of the small-face filter).
%
%   The on-face test is kept inline (rather than calling categorizeFixationsFace
%   per file) so each annotation CSV is parsed ONCE and reused across all
%   subjects -- it is otherwise identical to that function with MinFaceSizePx=0.
%
%   INPUTS
%     fixDir  : folder of '*_fix.mat'                    (e.g. ...\sac_fix)
%     annoDir : folder of face_block_B_movie_M_annotations.csv
%     logDir  : folder of '*_log.mat'                    (movie width/height/fps)
%
%   OPTIONS (defaults)
%     'Block'       2
%     'Margin'      25            on-face padding in screen px (as in the pipeline)
%     'ScreenSize'  [1920 1080]
%     'Thresholds'  [20 30 40 50 60 80 100]   candidate MinFaceSizePx (px)
%     'Plot'        true
%     'OutDir'      ''            if set, save the figure + threshold CSV here
%
%   OUTPUT
%     R : struct with the pooled per-fixation arrays, the all-boxes size array,
%         and the threshold table.
%
%   EXAMPLE
%     base = 'D:\Data\eyetracking_data';
%     R = faceSizeReport(fullfile(base,'sac_fix'), ...
%                        'D:\Data\Annotations\Faces', ...
%                        fullfile(base,'logFile'), 'OutDir', fullfile(base,'slide_figs'));

ip = inputParser;
ip.addParameter('Block', 2);
ip.addParameter('Margin', 25);
ip.addParameter('ScreenSize', [1920 1080]);
ip.addParameter('Thresholds', [20 30 40 50 60 80 100]);
ip.addParameter('Plot', true);
ip.addParameter('OutDir', '');
ip.parse(varargin{:});
opt = ip.Results;
scrW = opt.ScreenSize(1); scrH = opt.ScreenSize(2); B = opt.Block;

% --- Block-B fixation files -----------------------------------------------
fixFiles = dir(fullfile(fixDir, sprintf('*_movie_block_%d_movie_*_fix.mat', B)));
assert(~isempty(fixFiles), 'No block-%d *_fix.mat in %s', B, fixDir);

% movie numbers present for this block
movies = [];
for i = 1:numel(fixFiles)
    t = regexp(fixFiles(i).name, sprintf('movie_block_%d_movie_(\\d+)', B), 'tokens', 'once');
    if ~isempty(t), movies(end+1) = str2double(t{1}); end %#ok<AGROW>
end
movies = unique(movies);

% --- Parse each movie's annotation ONCE + cache geometry ------------------
FM   = containers.Map('KeyType','double','ValueType','any');    % frame -> Kx4 boxes
MAXF = containers.Map('KeyType','double','ValueType','double'); % last annotated frame
GEO  = containers.Map('KeyType','double','ValueType','any');    % [movieW movieH fps]
boxMin = []; boxMovie = [];                                     % every annotated box's min side
for m = movies
    ap = fullfile(annoDir, sprintf('face_block_%d_movie_%d_annotations.csv', B, m));
    if exist(ap,'file') ~= 2
        warning('faceSizeReport:noAnno', 'missing annotation for movie %d: %s', m, ap); continue;
    end
    [fmap, ~, ~] = loadFaceAnnotations(ap);            % boxes in MOVIE px
    FM(m) = fmap; MAXF(m) = max(cell2mat(keys(fmap)));
    for kk = cell2mat(keys(fmap))
        bx = fmap(kk);
        if ~isempty(bx)
            boxMin   = [boxMin;   min(bx(:,3), bx(:,4))];  %#ok<AGROW>
            boxMovie = [boxMovie; m*ones(size(bx,1),1)];   %#ok<AGROW>
        end
    end
    lg = dir(fullfile(logDir, sprintf('*_movie_block_%d_movie_%d_log.mat', B, m)));
    assert(~isempty(lg), 'no log for block %d movie %d', B, m);
    C = load(fullfile(lg(1).folder, lg(1).name), 'cfg'); mv = C.cfg.movie;
    GEO(m) = [double(mv.width) double(mv.height) double(mv.fps)];
end

% --- Loop fixations: label on-face + record nearest-face size -------------
onFace = false(0,1); minSide = zeros(0,1); fixMovie = zeros(0,1); durMs = zeros(0,1);
nOK = 0; nErr = 0;
for i = 1:numel(fixFiles)
    stem = regexprep(fixFiles(i).name, '_fix\.mat$', '');
    t = regexp(stem, sprintf('movie_block_%d_movie_(\\d+)', B), 'tokens', 'once');
    m = str2double(t{1});
    if ~isKey(FM, m), continue; end                    % no annotation for this movie
    g = GEO(m); movieW = g(1); movieH = g(2); fps = g(3);
    offX = (scrW - movieW)/2; offY = (scrH - movieH)/2;   % centered draw, scale = 1
    fmap = FM(m); maxFrame = MAXF(m);
    try
        S = load(fullfile(fixFiles(i).folder, fixFiles(i).name), 'events');
        fx = S.events(S.events.type == "fixation", :);
    catch, nErr = nErr + 1; continue;
    end
    mid = (fx.start_s + fx.end_s)/2;                   % fixation temporal midpoint (movie time)
    for j = 1:height(fx)
        fr = floor(mid(j)*fps);                        % 0-based movie frame
        if fr < 0 || fr > maxFrame, continue; end      % outside the movie -> excluded
        onf = false; sdMin = Inf; bestW = NaN; bestH = NaN;
        sx = fx.x(j); sy = fx.y(j);
        if isKey(fmap, fr)
            boxes = fmap(fr);
            for k = 1:size(boxes,1)
                bx = boxes(k,1)+offX; by = boxes(k,2)+offY; bw = boxes(k,3); bh = boxes(k,4);
                if sx>=bx-opt.Margin && sx<=bx+bw+opt.Margin && ...
                   sy>=by-opt.Margin && sy<=by+bh+opt.Margin
                    onf = true;                        % inside box + margin
                end
                dx = max([bx-sx, 0, sx-(bx+bw)]);      % signed distance to nearest edge
                dy = max([by-sy, 0, sy-(by+bh)]);
                if dx>0 || dy>0, sd = hypot(dx,dy);
                else,            sd = -min([sx-bx, (bx+bw)-sx, sy-by, (by+bh)-sy]); end
                if sd < sdMin, sdMin = sd; bestW = bw; bestH = bh; end
            end
        end
        onFace(end+1,1)   = onf;                       %#ok<AGROW>
        minSide(end+1,1)  = min(bestW, bestH);         %#ok<AGROW>  NaN if frame had no face
        fixMovie(end+1,1) = m;                         %#ok<AGROW>
        durMs(end+1,1)    = fx.dur_ms(j);              %#ok<AGROW>
    end
    nOK = nOK + 1;
end
fprintf('faceSizeReport: %d fix files (%d errors) | %d in-movie fixations | on-face %.1f%%\n', ...
    nOK, nErr, numel(onFace), 100*mean(onFace));

% --- Distribution + threshold (small-face cost) table ---------------------
landed = minSide(onFace & isfinite(minSide));          % size of the face each on-face fixation landed on
N = numel(onFace); nOn = sum(onFace);
Ts = opt.Thresholds(:);
tbl = table(Ts, ...
    arrayfun(@(T) 100*mean(boxMin < T), Ts), ...
    arrayfun(@(T) sum(onFace & minSide < T), Ts), ...
    arrayfun(@(T) 100*sum(onFace & minSide < T)/nOn, Ts), ...
    arrayfun(@(T) 100*sum(onFace & minSide < T)/N,   Ts), ...
    'VariableNames', {'threshold_px','pct_boxes_below','n_onface_below','pct_onface_lost','pct_all_lost'});

fprintf('\nface size min-side (screen px):\n');
fprintf('  all annotated faces (n=%d): median %.0f  IQR[%.0f-%.0f]\n', ...
    numel(boxMin), median(boxMin), prctile(boxMin,25), prctile(boxMin,75));
fprintf('  faces actually fixated (n=%d): median %.0f  IQR[%.0f-%.0f]\n\n', ...
    nOn, median(landed), prctile(landed,25), prctile(landed,75));
disp(tbl);

R = struct('onFace',onFace, 'minSide',minSide, 'fixMovie',fixMovie, 'durMs',durMs, ...
           'boxMin',boxMin, 'boxMovie',boxMovie, 'landed',landed, 'table',tbl, ...
           'nFixations',N, 'nOnFace',nOn, 'block',B);

% --- Figure ---------------------------------------------------------------
if opt.Plot
    TEAL=[14 124 134]/255; GREY=[174 185 194]/255; AMBER=[217 138 22]/255;
    MUT=[81 96 107]/255;   CH=[32 39 46]/255;
    fig = figure('Color','w','Position',[80 80 1150 440]);

    subplot(1,2,1); hold on;
    edges = 0:20:460;
    histogram(boxMin, edges, 'Normalization','probability', ...
        'FaceColor',GREY, 'EdgeColor','none', 'FaceAlpha',0.75);
    histogram(landed, edges, 'Normalization','probability', ...
        'DisplayStyle','stairs', 'EdgeColor',TEAL, 'LineWidth',2.2);
    xline(median(landed), ':', sprintf('median fixated %.0f px', median(landed)), ...
        'Color',CH, 'FontName','Arial', 'FontSize',9, 'LabelVerticalAlignment','top');
    for T = [40 60]
        xline(T, '--', sprintf('%d px', T), 'Color',AMBER, 'LineWidth',1.1, ...
            'FontName','Arial', 'FontSize',9, 'LabelVerticalAlignment','middle');
    end
    xlabel('face size \fontname{Arial}\rm min(width,height), screen px');
    ylabel('fraction of faces'); title('Face sizes: annotated vs. fixated');
    legend({sprintf('all annotated (n=%d)',numel(boxMin)), sprintf('fixated (n=%d)',nOn)}, ...
        'Box','off', 'Location','northeast');
    set(gca,'FontName','Arial','Box','off');

    subplot(1,2,2); hold on;
    Tsweep = 10:2:140;
    lostOn  = arrayfun(@(T) 100*mean(landed < T), Tsweep);
    lostAll = arrayfun(@(T) 100*sum(onFace & minSide < T)/N, Tsweep);
    plot(Tsweep, lostOn,  '-',  'Color',TEAL, 'LineWidth',2.4);
    plot(Tsweep, lostAll, '--', 'Color',MUT,  'LineWidth',1.8);
    for T = [40 60]
        y = 100*mean(landed < T);
        plot(T, y, 'o', 'Color',AMBER, 'MarkerFaceColor',AMBER);
        text(T+2, y+0.4, sprintf('%.1f%%', y), 'Color',AMBER, 'FontName','Arial', 'FontSize',9);
    end
    xlabel('MinFaceSizePx threshold (screen px)'); ylabel('% of trials lost');
    title('Cost of dropping small faces');
    legend({'% of on-face fixations','% of all fixations'}, 'Box','off', 'Location','northwest');
    set(gca,'FontName','Arial','Box','off');

    if ~isempty(opt.OutDir)
        if exist(opt.OutDir,'dir') ~= 7, mkdir(opt.OutDir); end
        exportgraphics(fig, fullfile(opt.OutDir, sprintf('face_size_block%d.png', B)), 'Resolution',200);
    end
end

% --- Save threshold table -------------------------------------------------
if ~isempty(opt.OutDir)
    if exist(opt.OutDir,'dir') ~= 7, mkdir(opt.OutDir); end
    writetable(tbl, fullfile(opt.OutDir, sprintf('face_size_block%d_thresholds.csv', B)));
end
end
