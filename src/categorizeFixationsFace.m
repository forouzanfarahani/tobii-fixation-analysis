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
%     'MinFaceSizePx' 0        faces with min(w,h) < this are ignored (too small
%                              to be reliable given tracker error); a fixation on
%                              such a face is flagged excluded_small_face instead
%                              of being counted as non-face. 0 = keep all (default).
%     'RelMargin'   0          if >0, per-box margin = max(Margin, RelMargin*
%                              min(w,h)); 0 = fixed Margin only (default).
%     'SmallFaceBufferPx' 35   exclusion band (px) around a DROPPED small face;
%                              a fixation within it is flagged excluded_small_face
%                              (near-miss just outside the small box), not
%                              non-face. Only active when MinFaceSizePx > 0.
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
%                  in_movie_area             fixation POSITION is on the movie
%                                            rectangle (false = letterbox
%                                            border / off-screen); off-area
%                                            fixations drop from BOTH
%                                            conditions -- off-content, not
%                                            face vs non-face
%                  face_w, face_h            size (px) of the face box the label
%                                            is based on (nearest qualifying box)
%                  n_faces                   # qualifying faces in the frame
%                  face_coverage             union face area / movie area for the
%                                            frame (a chance-level baseline for
%                                            landing on a face)
%                  excluded_small_face       fixation on OR near a face dropped for
%                                            being < MinFaceSizePx -- drop from
%                                            BOTH conditions, do not call non-face
%     summary  : struct with counts/proportions (by count and by time),
%                including n_ambiguous / prop_ambiguous, mean_face_coverage,
%                n_off_movie_area and prop_on_face_in_area.

ip = inputParser;
ip.addParameter('Margin', 25);
ip.addParameter('ScreenSize', [1920 1080]);
ip.addParameter('MovieSize', []);
ip.addParameter('FrameRate', []);
ip.addParameter('QCFrames', 3);
ip.addParameter('AmbiguousBufferPx', 25);   % |dist to box edge| <= this -> ambiguous
ip.addParameter('MinFaceSizePx', 0);        % ignore faces smaller than this (min side, px)
ip.addParameter('RelMargin', 0);            % >0: per-box margin = max(Margin, RelMargin*min(w,h))
ip.addParameter('SmallFaceBufferPx', 35);   % exclusion band (px) around DROPPED small faces (near-miss)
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
face_w   = nan(nfix,1);          % size (px) of the box the label is based on
face_h   = nan(nfix,1);
n_faces  = nan(nfix,1);          % # qualifying faces in the frame
face_coverage = nan(nfix,1);     % union face area / movie area for the frame
excluded_small_face = false(nfix,1);
in_movie_area = false(nfix,1);   % fixation position on movie content (vs letterbox/off-screen)
covCache = containers.Map('KeyType','double','ValueType','double');

mid_s = (fx.start_s + fx.end_s)/2;      % fixation temporal midpoint (movie time)
for i = 1:nfix
    fr = floor(mid_s(i) * fps);         % 0-based movie frame
    frame(i) = fr;
    if fr < 0 || fr > maxFrame, continue; end
    in_movie(i) = true;
    in_movie_area(i) = fx.x(i) >= offX && fx.x(i) <= offX+movieW && fx.y(i) >= offY && fx.y(i) <= offY+movieH;
    if ~isKey(frameMap, fr), continue; end   % frame not annotated -> non-face
    boxes = frameMap(fr);                     % Kx4 in movie coords
    if isempty(boxes)                          % annotated, no face -> non-face
        n_faces(i) = 0; face_coverage(i) = 0; continue;
    end

    % Split faces into "qualifying" (big enough) and "too small". With the
    % default MinFaceSizePx = 0 nothing is filtered and this reduces to the
    % original behaviour.
    minSide = min(boxes(:,3), boxes(:,4));
    isSmall = opt.MinFaceSizePx > 0 & minSide < opt.MinFaceSizePx;
    qual  = boxes(~isSmall, :);
    small = boxes( isSmall, :);
    n_faces(i) = size(qual,1);

    % frame face coverage (union area / movie area) over qualifying faces,
    % cached per frame since many fixations share a frame.
    if isKey(covCache, fr)
        face_coverage(i) = covCache(fr);
    else
        c = boxUnionCoverage(qual, movieW, movieH);
        covCache(fr) = c; face_coverage(i) = c;
    end

    sx = fx.x(i); sy = fx.y(i);
    sd_min = Inf; bestW = NaN; bestH = NaN;   % nearest qualifying box + its size
    for k = 1:size(qual,1)
        bx = qual(k,1)+offX; by = qual(k,2)+offY; bw = qual(k,3); bh = qual(k,4);
        mrg = opt.Margin;
        if opt.RelMargin > 0, mrg = max(opt.Margin, opt.RelMargin*min(bw,bh)); end
        % on_face: inside box expanded by the (possibly size-relative) margin
        if sx >= bx-mrg && sx <= bx+bw+mrg && sy >= by-mrg && sy <= by+bh+mrg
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
        if sd < sd_min, sd_min = sd; bestW = bw; bestH = bh; end
    end
    if isfinite(sd_min)
        dist_to_face_px(i) = sd_min;
        ambiguous(i) = abs(sd_min) <= opt.AmbiguousBufferPx;   % near a box edge
        face_w(i) = bestW; face_h(i) = bestH;
    end

    % Flag fixations on OR near a face we dropped for being too small, so they
    % can be excluded from BOTH conditions instead of silently counted as
    % non-face. The band is widened by SmallFaceBufferPx to also catch
    % near-miss fixations that tracker error pushed just outside the small box
    % (they otherwise leak into the non-face condition). Skip fixations already
    % on a qualifying face.
    if ~on_face(i)
        for k = 1:size(small,1)
            bx = small(k,1)+offX; by = small(k,2)+offY; bw = small(k,3); bh = small(k,4);
            bmrg = max(opt.Margin, opt.SmallFaceBufferPx);
            if opt.RelMargin > 0, bmrg = max(bmrg, opt.RelMargin*min(bw,bh)); end
            if sx >= bx-bmrg && sx <= bx+bw+bmrg && sy >= by-bmrg && sy <= by+bh+bmrg
                excluded_small_face(i) = true;
            end
        end
    end
end


fixTable = table(fx.sub_id, fx.exp_id, fx.start_s, fx.dur_ms, ...
    fx.start_tobii_us, fx.end_tobii_us, fx.x, fx.y, frame, ...
    on_face, dist_to_face_px, ambiguous, in_movie, in_movie_area, ...
    face_w, face_h, n_faces, face_coverage, excluded_small_face, ...
    'VariableNames', {'sub_id','exp_id','onset_s','dur_ms', ...
    'start_tobii_us','end_tobii_us','x','y','frame', ...
    'on_face','dist_to_face_px','ambiguous','in_movie','in_movie_area', ...
    'face_w','face_h','n_faces','face_coverage','excluded_small_face'});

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
summary.mean_face_coverage= mean(fixTable.face_coverage(im), 'omitnan');  % chance baseline
summary.n_excluded_small_face = sum(fixTable.excluded_small_face & im);
summary.n_off_movie_area  = sum(~fixTable.in_movie_area & im);   % valid frame but off the movie content
imaTmp = im & fixTable.in_movie_area;
summary.prop_on_face_in_area = sum(fixTable.on_face & imaTmp) / max(sum(imaTmp),1);
summary.min_face_size_px  = opt.MinFaceSizePx;
summary.rel_margin        = opt.RelMargin;
summary.n_faces_parsed    = nBoxes;
summary.movie_size        = [movieW movieH];
summary.offset            = [offX offY];

fprintf(['Face categorization: %d in-movie fixations | on-face %d (%.1f%%) | ' ...
         'time-on-face %.1f%% | ambiguous %d (%.1f%%) | face-coverage %.1f%% | offset [%d %d]\n'], ...
    nIn, summary.n_on_face, 100*summary.prop_on_face, ...
    100*summary.prop_time_on_face, summary.n_ambiguous, ...
    100*summary.prop_ambiguous, 100*summary.mean_face_coverage, offX, offY);
fprintf('  off-movie-area: %d (%.1f%%) | on-face within movie area: %.1f%%\n', summary.n_off_movie_area, 100*summary.n_off_movie_area/max(nIn,1), 100*summary.prop_on_face_in_area);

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
        opt.Margin, opt.RelMargin, opt.QCFrames, stem, opt.OutDir);
end

end

% =========================================================================
function qcFaceOverlay(fixTable, frameMap, offX, offY, movieW, movieH, ...
                       scrW, scrH, margin, relMargin, nFrames, stem, outDir)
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
        mrg = margin; if relMargin > 0, mrg = max(margin, relMargin*min(B(k,3),B(k,4))); end
        rectangle(ax,'Position',[B(k,1)+offX-mrg B(k,2)+offY-mrg ...
            B(k,3)+2*mrg B(k,4)+2*mrg],'EdgeColor',[0 .6 0],'LineStyle','--');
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

% =========================================================================
function cov = boxUnionCoverage(boxes, movieW, movieH)
% Union area of the face boxes as a fraction of the movie area, via a coarse
% raster (handles overlaps; exact enough for a chance-level baseline). Boxes
% are clipped to the movie bounds.
if isempty(boxes), cov = 0; return; end
g = 200;
mask = false(g, g);
for k = 1:size(boxes,1)
    x0 = boxes(k,1)/movieW;                 x1 = (boxes(k,1)+boxes(k,3))/movieW;
    y0 = boxes(k,2)/movieH;                 y1 = (boxes(k,2)+boxes(k,4))/movieH;
    ci = max(1, floor(x0*g)+1) : min(g, ceil(x1*g));
    ri = max(1, floor(y0*g)+1) : min(g, ceil(y1*g));
    if ~isempty(ci) && ~isempty(ri), mask(ri, ci) = true; end
end
cov = sum(mask(:)) / (g*g);
end
