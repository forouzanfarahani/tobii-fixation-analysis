function inspectAssignment(faceMatPath, facePath, logPath, frameDir, varargin)
%INSPECTASSIGNMENT  Interactive check of on-face / non-face fixation labels.
%
%   inspectAssignment(faceMatPath, facePath, logPath, frameDir)
%   inspectAssignment(..., 'FramePattern','frame_%d.jpg', 'Margin',25, 'Only','')
%
%   Steps through fixations and, for each, shows the actual movie frame
%   (frame_N.jpg, screen resolution with the movie centered) with:
%     - the face box(es) for that frame (movie coords + centering offset)
%     - the fixation dot at its screen (x,y): RED = labeled on-face,
%       BLUE = non-face; a YELLOW ring marks an ambiguous (near-edge) fixation
%   so you can visually confirm each on-face/non-face call.
%
%   INPUTS
%     faceMatPath : '<stem>_face.mat' from categorizeFixationsFace (has fixTable)
%     facePath    : the VIA face-annotation CSV (for the boxes)
%     logPath     : '<stem>_log.mat' (for cfg.movie width/height -> offset)
%     frameDir    : folder holding the movie frame images (frame_N.jpg)
%
%   NAVIGATION (click the figure first)
%     right / left arrow : next / previous fixation
%     f : cycle filter (all -> on-face -> non-face -> ambiguous -> all)
%     j : jump to a fixation number
%
%   The dot is in SCREEN coords (drawn directly); boxes are movie coords + the
%   centering offset (screen-movie)/2, matching the frame image.

ip = inputParser;
ip.addParameter('FramePattern', 'frame_%d.jpg');
ip.addParameter('ScreenSize', [1920 1080]);
ip.addParameter('Margin', 25);
ip.addParameter('Only', '');     % '', 'face', 'nonface', 'ambiguous'
ip.parse(varargin{:});
opt = ip.Results;
scrW = opt.ScreenSize(1); scrH = opt.ScreenSize(2);

% ---- Load fixations, boxes, geometry -------------------------------------
Sf = load(faceMatPath, 'fixTable'); FT = Sf.fixTable;
[frameMap, ~, ~] = loadFaceAnnotations(facePath);
C = load(logPath, 'cfg'); mv = C.cfg.movie;
movieW = double(mv.width); movieH = double(mv.height);
offX = (scrW - movieW)/2; offY = (scrH - movieH)/2;

% Only fixations that fall within the movie (have a real frame)
FT = FT(FT.in_movie, :);
[~, stem] = fileparts(faceMatPath);

% filter state
filters = {'', 'face', 'nonface', 'ambiguous'};
fi = find(strcmp(opt.Only, filters), 1); if isempty(fi), fi = 1; end
idxList = buildList();
cur = 1;

fig = figure('Color','w','Position',[60 60 1000 620], 'Name', stem, ...
    'NumberTitle','off');
ax = axes(fig);
set(fig, 'WindowKeyPressFcn', @onKey);
show();

% ======================= nested functions ================================
    function L = buildList()
        switch filters{fi}
            case 'face',      keep = FT.on_face;
            case 'nonface',   keep = ~FT.on_face;
            case 'ambiguous', keep = FT.ambiguous;
            otherwise,        keep = true(height(FT),1);
        end
        L = find(keep);
        if isempty(L), L = (1:height(FT)).'; end   % fall back to all
    end

    function show()
        r = idxList(cur);
        fr = FT.frame(r);
        cla(ax); hold(ax,'on');

        % frame image (screen-res, movie centered)
        imgFile = fullfile(frameDir, sprintf(opt.FramePattern, fr));
        if exist(imgFile, 'file') == 2
            img = imread(imgFile);
            image(ax, 'XData',[0 size(img,2)], 'YData',[0 size(img,1)], 'CData', img);
        else
            text(ax, scrW/2, scrH/2, sprintf('(no image: %s)', ...
                sprintf(opt.FramePattern, fr)), 'HorizontalAlignment','center');
        end

        % movie area outline
        rectangle(ax,'Position',[offX offY movieW movieH], ...
            'EdgeColor',[0 0.5 1],'LineStyle',':');

        % face box(es) for this frame (movie coords + offset)
        if isKey(frameMap, fr)
            B = frameMap(fr);
            for k = 1:size(B,1)
                rectangle(ax,'Position',[B(k,1)+offX B(k,2)+offY B(k,3) B(k,4)], ...
                    'EdgeColor',[0 1 0],'LineWidth',2);
                rectangle(ax,'Position',[B(k,1)+offX-opt.Margin B(k,2)+offY-opt.Margin ...
                    B(k,3)+2*opt.Margin B(k,4)+2*opt.Margin], ...
                    'EdgeColor',[0 1 0],'LineStyle','--');
            end
        end

        % fixation dot (screen coords, drawn directly)
        if FT.on_face(r), fc = [1 0 0]; else, fc = [0 0.4 1]; end
        plot(ax, FT.x(r), FT.y(r), 'o', 'MarkerSize',13, ...
            'MarkerFaceColor',fc, 'MarkerEdgeColor','k', 'LineWidth',1);
        if FT.ambiguous(r)
            plot(ax, FT.x(r), FT.y(r), 'o', 'MarkerSize',20, ...
                'MarkerEdgeColor',[1 0.85 0], 'LineWidth',2);
        end

        axis(ax,'ij'); xlim(ax,[0 scrW]); ylim(ax,[0 scrH]);
        set(ax,'XTick',[],'YTick',[]);
        dtxt = 'NaN'; if ~isnan(FT.dist_to_face_px(r)), dtxt = sprintf('%.0f', FT.dist_to_face_px(r)); end
        title(ax, sprintf(['%s   fix %d/%d (filter: %s)   frame %d   onset %.2fs   ' ...
            'dur %.0fms   on\\_face=%d   dist=%s px   amb=%d'], stem, cur, numel(idxList), ...
            tern(isempty(filters{fi}),'all',filters{fi}), fr, FT.onset_s(r), FT.dur_ms(r), ...
            FT.on_face(r), dtxt, FT.ambiguous(r)), 'Interpreter','tex');
        hold(ax,'off');
    end

    function onKey(~, ev)
        switch ev.Key
            case 'rightarrow', cur = min(numel(idxList), cur+1); show();
            case 'leftarrow',  cur = max(1, cur-1);             show();
            case 'f'
                fi = mod(fi, numel(filters)) + 1;
                idxList = buildList(); cur = 1; show();
            case 'j'
                a = inputdlg('Go to fixation number:','Jump',1,{num2str(cur)});
                if ~isempty(a)
                    v = round(str2double(a{1}));
                    if isfinite(v), cur = min(numel(idxList), max(1, v)); show(); end
                end
        end
    end

    function s = tern(c, a, b), if c, s = a; else, s = b; end, end
end
