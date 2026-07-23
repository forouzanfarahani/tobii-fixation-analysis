function R = faceNearMissReport(fixDir, annoDir, logDir, varargin)
%FACENEARMISSREPORT  Are small faces unwatched, or just un-detected?
%
%   R = faceNearMissReport(fixDir, annoDir, logDir, ...)
%
%   For every block-B fixation whose frame contains >=1 face, this finds the
%   NEAREST face box, its size (min side, screen px) and the signed distance
%   from gaze to that box edge (same geometry as categorizeFixationsFace:
%   movie drawn centered, scale = 1). It then asks whether small faces are
%   genuinely not looked at, or are looked at but missed by the fixed margin:
%
%     * signed-distance profile -- for small vs big nearest faces, the % of
%       fixations that land inside / just outside (near-miss) / far. A pile-up
%       just outside the box for small (but not big) faces = missed looks.
%     * margin sensitivity -- on-face rate (dist <= M) as the margin M grows.
%       A steep rise for small faces but a flat one for big faces means the
%       small-face labels are margin-limited (detection), not behaviour.
%
%   This is the analysis behind the "small faces" slide.
%
%   INPUTS
%     fixDir  : folder of '*_fix.mat'                    (e.g. ...\sac_fix)
%     annoDir : folder of face_block_B_movie_M_annotations.csv
%     logDir  : folder of '*_log.mat'
%
%   OPTIONS (defaults)
%     'Block'       2
%     'ScreenSize'  [1920 1080]
%     'SmallMax'    40          nearest face < this = "small" bin (px)
%     'BigMin'      150         nearest face >= this = "big" bin (px)
%     'Margins'     [25 50 75 100]   margins to sweep (px)
%     'Plot'        true
%     'OutDir'      ''          if set, save the figure + a CSV here
%
%   OUTPUT
%     R : struct with SD (nearest signed dist), NS (nearest min-side), the bin
%         masks, the distance-profile table and the margin-sweep table.

ip = inputParser;
ip.addParameter('Block', 2);
ip.addParameter('ScreenSize', [1920 1080]);
ip.addParameter('SmallMax', 40);
ip.addParameter('BigMin', 150);
ip.addParameter('Margins', [25 50 75 100]);
ip.addParameter('Plot', true);
ip.addParameter('OutDir', '');
ip.parse(varargin{:});
opt = ip.Results;
scrW = opt.ScreenSize(1); scrH = opt.ScreenSize(2); B = opt.Block;

% --- movies present for this block ----------------------------------------
fixFiles = dir(fullfile(fixDir, sprintf('*_movie_block_%d_movie_*_fix.mat', B)));
assert(~isempty(fixFiles), 'No block-%d *_fix.mat in %s', B, fixDir);
movies = [];
for i = 1:numel(fixFiles)
    t = regexp(fixFiles(i).name, sprintf('movie_block_%d_movie_(\\d+)', B), 'tokens', 'once');
    if ~isempty(t), movies(end+1) = str2double(t{1}); end %#ok<AGROW>
end
movies = unique(movies);

% --- parse each annotation once + cache geometry --------------------------
FM = containers.Map('KeyType','double','ValueType','any');
MAXF = containers.Map('KeyType','double','ValueType','double');
GEO  = containers.Map('KeyType','double','ValueType','any');
for m = movies
    ap = fullfile(annoDir, sprintf('face_block_%d_movie_%d_annotations.csv', B, m));
    if exist(ap,'file') ~= 2, warning('faceNearMissReport:noAnno','missing %s', ap); continue; end
    [fmap,~,~] = loadFaceAnnotations(ap);
    FM(m) = fmap; MAXF(m) = max(cell2mat(keys(fmap)));
    lg = dir(fullfile(logDir, sprintf('*_movie_block_%d_movie_%d_log.mat', B, m)));
    assert(~isempty(lg), 'no log for block %d movie %d', B, m);
    C = load(fullfile(lg(1).folder, lg(1).name), 'cfg'); mv = C.cfg.movie;
    GEO(m) = [double(mv.width) double(mv.height) double(mv.fps)];
end

% --- loop fixations: nearest-box signed distance + size -------------------
SD = zeros(0,1); NS = zeros(0,1);
for i = 1:numel(fixFiles)
    t = regexp(fixFiles(i).name, sprintf('movie_block_%d_movie_(\\d+)', B), 'tokens', 'once');
    m = str2double(t{1});
    if ~isKey(FM, m), continue; end
    g = GEO(m); movieW=g(1); movieH=g(2); fps=g(3);
    offX = (scrW-movieW)/2; offY = (scrH-movieH)/2;
    fmap = FM(m); maxFrame = MAXF(m);
    try
        S = load(fullfile(fixFiles(i).folder, fixFiles(i).name), 'events');
        fx = S.events(S.events.type=="fixation", :);
    catch, continue;
    end
    mid = (fx.start_s + fx.end_s)/2;
    for j = 1:height(fx)
        fr = floor(mid(j)*fps);
        if fr < 0 || fr > maxFrame || ~isKey(fmap, fr), continue; end
        boxes = fmap(fr); if isempty(boxes), continue; end
        sx = fx.x(j); sy = fx.y(j); sdMin = Inf; ns = NaN;
        for k = 1:size(boxes,1)
            bx = boxes(k,1)+offX; by = boxes(k,2)+offY; bw = boxes(k,3); bh = boxes(k,4);
            dx = max([bx-sx, 0, sx-(bx+bw)]);
            dy = max([by-sy, 0, sy-(by+bh)]);
            if dx>0 || dy>0, sd = hypot(dx,dy);
            else,            sd = -min([sx-bx, (bx+bw)-sx, sy-by, (by+bh)-sy]); end
            if sd < sdMin, sdMin = sd; ns = min(bw,bh); end
        end
        SD(end+1,1) = sdMin; NS(end+1,1) = ns; %#ok<AGROW>
    end
end

% --- bins + tables --------------------------------------------------------
small = NS < opt.SmallMax;
med   = NS >= opt.SmallMax & NS < opt.BigMin;
big   = NS >= opt.BigMin;
fprintf('faceNearMissReport: %d fixations near a face | small=%d med=%d big=%d\n', ...
    numel(SD), sum(small), sum(med), sum(big));

prof = @(sel) [100*mean(SD(sel)<=0), 100*mean(SD(sel)>0 & SD(sel)<=15), ...
               100*mean(SD(sel)>15 & SD(sel)<=35), 100*mean(SD(sel)>35 & SD(sel)<=60), ...
               100*mean(SD(sel)>60)];
distTbl = array2table([prof(small); prof(med); prof(big)], ...
    'VariableNames', {'inside','d0_15','d15_35','d35_60','d_over60'}, ...
    'RowNames', {'small','med','big'});
Ms = opt.Margins(:).';
onface = @(sel) arrayfun(@(M) 100*mean(SD(sel)<=M), Ms);
marginTbl = array2table([onface(small); onface(med); onface(big)], ...
    'VariableNames', compose('M%d', Ms), 'RowNames', {'small','med','big'});

fprintf('\nsigned-distance profile (%% of fixations in bin):\n'); disp(distTbl);
fprintf('on-face %% vs margin (dist <= M):\n'); disp(marginTbl);

R = struct('SD',SD,'NS',NS,'small',small,'med',med,'big',big, ...
           'distProfile',distTbl,'marginSweep',marginTbl,'block',B);

% --- figure (the "small faces" slide) -------------------------------------
if opt.Plot
    AMBER=[217 138 22]/255; TEAL=[14 124 134]/255; GREY=[174 185 194]/255; CH=[32 39 46]/255;
    fig = figure('Color','w','Position',[80 80 1150 430]);

    subplot(1,2,1); hold on;
    vals = [prof(small); prof(big)].';        % 5 categories x 2 groups
    hb = bar(vals, 'grouped', 'EdgeColor','none');
    hb(1).FaceColor = AMBER; hb(2).FaceColor = TEAL;
    set(gca,'XTick',1:5,'XTickLabel',{'inside','0-15','15-35','35-60','>60'});
    xlabel('signed distance to nearest face edge (px)'); ylabel('% of fixations in bin');
    title('Small faces: gaze piles up just outside the box');
    legend({sprintf('nearest < %d px (n=%d)',opt.SmallMax,sum(small)), ...
            sprintf('nearest \\geq %d px (n=%d)',opt.BigMin,sum(big))}, 'Box','off','Location','north');
    set(gca,'FontName','Arial','Box','off');

    subplot(1,2,2); hold on;
    plot(Ms, onface(small), '-o','Color',AMBER,'LineWidth',2.4,'MarkerFaceColor',AMBER);
    plot(Ms, onface(med),   '-o','Color',GREY, 'LineWidth',2.0,'MarkerFaceColor',GREY);
    plot(Ms, onface(big),   '-o','Color',TEAL, 'LineWidth',2.4,'MarkerFaceColor',TEAL);
    xlabel('on-face margin (px)'); ylabel('on-face rate (%)');
    title('On-face rate vs margin: small faces are margin-limited');
    legend({'small','medium','big'}, 'Box','off','Location','southeast');
    set(gca,'FontName','Arial','Box','off','XTick',Ms);

    if ~isempty(opt.OutDir)
        if exist(opt.OutDir,'dir')~=7, mkdir(opt.OutDir); end
        exportgraphics(fig, fullfile(opt.OutDir, sprintf('nearmiss_block%d.png',B)), 'Resolution',200);
    end
end

if ~isempty(opt.OutDir)
    if exist(opt.OutDir,'dir')~=7, mkdir(opt.OutDir); end
    writetable(distTbl,   fullfile(opt.OutDir, sprintf('nearmiss_block%d_distprofile.csv',B)), 'WriteRowNames',true);
    writetable(marginTbl, fullfile(opt.OutDir, sprintf('nearmiss_block%d_marginsweep.csv',B)), 'WriteRowNames',true);
end
end
