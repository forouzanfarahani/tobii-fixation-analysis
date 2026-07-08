function [fixTable, summary] = categorizeFixationsFace(fixPath, facePath, logPath, varargin)
%CATEGORIZEFIXATIONSFACE  Label each fixation as on-face or non-face.
%
%   [fixTable, summary] = categorizeFixationsFace(fixPath, facePath, logPath, ...)
%
%   Uses the fixations from our ClusterFix pipeline (their mean position, in
%   SCREEN pixels, with start_s already relative to movie onset), tests each
%   against the face bounding boxes at the fixation's MIDPOINT movie frame, and
%   flags on_face. Movie boxes are mapped to screen coordinates using the fact
%   that movies_task.m draws the movie native-size and CENTERED (no destination
%   rect), i.e. a translation by (screen-movie)/2, NOT a scale.
%
%   INPUTS
%     fixPath  : path to '<stem>_fix.mat' from processMovie (uses .events).
%     facePath : path to the VIA face-annotation CSV for this movie.
%     logPath  : path to '<stem>_log.mat' (reads cfg.movie width/height/fps).
%
%   NAME-VALUE OPTIONS (defaults)
%     'Margin'      25         face-box padding in SCREEN px (tracker error)
%     'ScreenSize'  [1920 1080] display resolution in px
%     'MovieSize'   []         [w h] movie px; [] -> read cfg.movie.width/height
%     'FrameRate'   []         movie fps;   [] -> read cfg.movie.fps
%     'QCFrames'    3          number of face-containing frames to plot (0=off)
%     'AmbiguousBufferPx' 25   |dist to nearest box edge| <= this -> ambiguous
%     'OutDir'      ''         if set, save table (.mat/.csv) and QC png here
%
%   OUTPUTS
%     fixTable : per-fixation table with columns:
%                  sub_id, exp_id            identifiers (for pooling later)
%                  onset_s                   onset relative to movie onset (s)
%                  dur_ms                    duration (ms)
%                  start_tobii_us,end_tobii_us  absolute Tobii time (us) --
%                                            the bridge to the neural clock
%                  x, y                      fixation mean position (screen px)
%                  frame                     movie frame at fixation midpoint
%                  on_face                   in a face box (+Margin)
%                  dist_to_face_px           signed dist to nearest box edge
%                                            (<0 inside, >0 outside, NaN if the
%                                            frame has no face)
%                  ambiguous                 near a box edge (borderline) --
%                                            drop from both conditions for the
%                                            neural contrast
%                  in_movie                  fixation falls within the movie
%                                            span (false ones excluded from
%                                            the summary)
%     summary  : struct with counts/proportions (by count and by time),
%                including n_ambiguous / prop_ambiguous.

ip = inputParser;
ip.addParameter('Margin', 25);
ip.addParameter('ScreenSize', [1920 1080]);
ip.addParameter('MovieSize', []);
ip.addParameter('FrameRate', []);
ip.addParameter('QCFrames', 3);
ip.addParameter('AmbiguousBufferPx', 25);   % |dist to box edge| <= this -> ambiguous
ip.addParameter('OutDir', '');
ip.parse(varargin{:});
opt = ip.Results;
scrW = opt.ScreenSize(1); scrH = opt.ScreenSize(2);

% ---- Movie geometry / fps from the log (unless overridden) ---------------
movieSize = opt.MovieSize; fps = opt.FrameRate;
if isempty(movieSize) || isempty(fps)
    C = load(logPath, 'cfg'); mv = C.cfg.movie;
    if isempty(movieSize), movieSize = [double(mv.width) double(mv.height)]; end
    if isempty(fps),       fps       = double(mv.fps); end
end
movieW = movieSize(1); movieH = movieSize(2);

% ---- Fixations from our events table -------------------------------------
S = load(fixPath, 'events');
ev = S.events;
fx = ev(ev.type == "fixation", :);

% ---- Face annotations ----------------------------------------------------
[frameMap, annoRes, nBoxes] = loadFaceAnnotations(facePath);
maxFrame = max(cell2mat(keys(frameMap)));

% Sanity: boxes must be in the movie's coordinate space, not the screen's.
if any(abs(annoRes - [movieW movieH]) > 0.1*[movieW movieH])
    warning('categorizeFixationsFace:resMismatch', ...
        ['Annotation resolution (%d x %d) does not match movie (%d x %d). ' ...
         'Boxes may be in a different space -- check before trusting results.'], ...
        annoRes(1), annoRes(2), movieW, movieH);
end

% Native-centered draw -> movie->screen is a translation, scale = 1.
offX = (scrW - movieW)/2;
offY = (scrH - movieH)/2;

% ---- Categorize ----------------------------------------------------------
nfix = height(fx);
frame    = nan(nfix,1);
on_face  = false(nfix,1);
in_movie = false(nfix,1);
dist_to_face_px = nan(nfix,1);   % signed: <0 inside a box, >0 outside, NaN if no face
ambiguous = false(nfix,1);

mid_s = (fx.start_s + fx.end_s)/2;      % fixation temporal midpoint (movie time)
for i = 1:nfix
    fr = floor(mid_s(i) * fps);         % 0-based movie frame
    frame(i) = fr;
    if fr < 0 || fr > maxFrame, continue; end
    in_movie(i) = true;
    if ~isKey(frameMap, fr), continue; end   % frame not annotated -> non-face
    boxes = frameMap(fr);                     % Kx4 in movie coords
    if isempty(boxes), continue; end          % annotated, no face -> non-face

    sx = fx.x(i); sy = fx.y(i);
    sd_min = Inf;                             % nearest signed distance to a face box
    for k = 1:size(boxes,1)
        bx = boxes(k,1)+offX; by = boxes(k,2)+offY; bw = boxes(k,3); bh = boxes(k,4);
        % on_face: inside box expanded by Margin (rectangle test, unchanged)
        if sx >= bx-opt.Margin && sx <= bx+bw+opt.Margin && ...
           sy >= by-opt.Margin && sy <= by+bh+opt.Margin
            on_face(i) = true;
        end
        % signed distance to this box edge (<0 inside, >0 outside)
        dx = max([bx - sx, 0, sx - (bx+bw)]);
        dy = max([by - sy, 0, sy - (by+bh)]);
        if dx > 0 || dy > 0
            sd = hypot(dx, dy);                          % outside
        else
            sd = -min([sx-bx, (bx+bw)-sx, sy-by, (by+bh)-sy]);  % inside (depth)
        end
        if sd < sd_min, sd_min = sd; end
    end
    dist_to_face_px(i) = sd_min;
    ambiguous(i) = abs(sd_min) <= opt.AmbiguousBufferPx;   % near a box edge
end


fixTable = table(fx.sub_id, fx.exp_id, fx.start_s, fx.dur_ms, ...
    fx.start_tobii_us, fx.end_tobii_us, fx.x, fx.y, frame, ...
    on_face, dist_to_face_px, ambiguous, in_movie, ...
    'VariableNames', {'sub_id','exp_id','onset_s','dur_ms', ...
    'start_tobii_us','end_tobii_us','x','y','frame', ...
    'on_face','dist_to_face_px','ambiguous','in_movie'});

% ---- Summary (over in-movie fixations) -----------------------------------
im = fixTable.in_movie;
nIn = sum(im);
summary = struct();
summary.n_fixations       = nIn;
summary.n_on_face         = sum(fixTable.on_face & im);
summary.prop_on_face      = summary.n_on_face / max(nIn,1);
tOn  = sum(fixTable.dur_ms(fixTable.on_face & im));
tAll = sum(fixTable.dur_ms(im));
summary.time_on_face_ms   = tOn;
summary.total_time_ms     = tAll;
summary.prop_time_on_face = tOn / max(tAll,1);
summary.n_ambiguous       = sum(fixTable.ambiguous & im);
summary.prop_ambiguous    = summary.n_ambiguous / max(nIn,1);
summary.n_faces_parsed    = nBoxes;
summary.movie_size        = [movieW movieH];
summary.offset            = [offX offY];

fprintf(['Face categorization: %d in-movie fixations | on-face %d (%.1f%%) | ' ...
         'time-on-face %.1f%% | ambiguous %d (%.1f%%) | offset [%d %d]\n'], ...
    nIn, summary.n_on_face, 100*summary.prop_on_face, ...
    100*summary.prop_time_on_face, summary.n_ambiguous, ...
    100*summary.prop_ambiguous, offX, offY);

% ---- Save ----------------------------------------------------------------
[~, stem] = fileparts(fixPath); stem = regexprep(stem, '_fix$', '');
if ~isempty(opt.OutDir)
    if exist(opt.OutDir,'dir') ~= 7, mkdir(opt.OutDir); end
    save(fullfile(opt.OutDir, [stem '_face.mat']), 'fixTable', 'summary');
    writetable(fixTable, fullfile(opt.OutDir, [stem '_face.csv']));
end

% ---- QC overlay ----------------------------------------------------------
if opt.QCFrames > 0
    qcFaceOverlay(fixTable, frameMap, offX, offY, movieW, movieH, scrW, scrH, ...
        opt.Margin, opt.QCFrames, stem, opt.OutDir);
end

end

% =========================================================================
function qcFaceOverlay(fixTable, frameMap, offX, offY, movieW, movieH, ...
                       scrW, scrH, margin, nFrames, stem, outDir)
% Draw a few face-containing frames with boxes + fixations to verify alignment.
faceFrames = fixTable.frame(fixTable.on_face & fixTable.in_movie);
faceFrames = unique(faceFrames(~isnan(faceFrames)));
if isempty(faceFrames)
    % fall back to any annotated frame that has a face
    ks = cell2mat(keys(frameMap));
    faceFrames = ks(arrayfun(@(f) ~isempty(frameMap(f)), ks));
end
if isempty(faceFrames), return; end
pick = faceFrames(round(linspace(1, numel(faceFrames), min(nFrames,numel(faceFrames)))));

fig = figure('Color','w','Position',[100 100 1200 300*numel(pick)]);
for idx = 1:numel(pick)
    fr = pick(idx);
    ax = subplot(numel(pick),1,idx); hold(ax,'on');
    rectangle(ax,'Position',[0 0 scrW scrH],'EdgeColor','k');                 % screen
    rectangle(ax,'Position',[offX offY movieW movieH],'EdgeColor',[0 0 1],'LineStyle',':'); % movie area
    B = frameMap(fr);
    for k = 1:size(B,1)
        rectangle(ax,'Position',[B(k,1)+offX B(k,2)+offY B(k,3) B(k,4)], ...
            'EdgeColor',[0 .6 0],'LineWidth',1.5);
        rectangle(ax,'Position',[B(k,1)+offX-margin B(k,2)+offY-margin ...
            B(k,3)+2*margin B(k,4)+2*margin],'EdgeColor',[0 .6 0],'LineStyle','--');
    end
    sel = fixTable.frame == fr;
    onf = sel & fixTable.on_face;
    plot(ax, fixTable.x(sel & ~fixTable.on_face), fixTable.y(sel & ~fixTable.on_face), ...
        'o','MarkerEdgeColor',[.6 .6 .6]);
    plot(ax, fixTable.x(onf), fixTable.y(onf), 'o','MarkerFaceColor',[1 0 0],'MarkerEdgeColor','k');
    axis(ax,'ij'); xlim(ax,[0 scrW]); ylim(ax,[0 scrH]);
    title(ax, sprintf('frame %d  (green=face box, dashed=+margin, red=on-face fix)', fr));
    hold(ax,'off');
end
if ~isempty(outDir)
    png = fullfile(outDir, [stem '_face_QC.png']);
    try, exportgraphics(fig, png, 'Resolution',150); catch, print(fig, png, '-dpng'); end
    close(fig);
end
end
