function R = faceDwellReport(faceDir, varargin)
%FACEDWELLREPORT  Gaze-bout ("dwell") structure of fixations, before any iEEG.
%
%   R = faceDwellReport(faceDir, ...)
%
%   A DWELL is a run of consecutive same-condition fixations whose gaze stays
%   within DwellRadiusPx of the previous one and whose inter-fixation gap is
%   below DwellMaxGapMs, i.e. a bout of looking at the same area (the same face,
%   or the same non-face region). Merging such fixations gives a longer,
%   content-stable window than a single fixation. This report answers, purely
%   from the eye data: how often do dwells actually contain more than one
%   fixation, how much longer are they, and how many reach the window lengths a
%   low-frequency coupling analysis needs -- separately for face and non-face,
%   and per subject.
%
%   Reads the same '<sub>_movie_block_B_movie_M_face.csv' as the cascade
%   (columns onset_s, dur_ms, x, y, on_face, ambiguous, in_movie,
%   in_movie_area, start_tobii_us).
%
%   OPTIONS (defaults)
%     'Block'          2
%     'Movies'         [1 2 3]
%     'Subjects'       {}            {} = all found; else e.g. {'NY950','NY960'}
%     'RequireInMovie' true          in_movie & in_movie_area
%     'AmbiguousMode'  'face'        'face' | 'strict'
%     'DwellRadiusPx'  120           max gaze shift between fixations in a dwell
%     'DwellMaxGapMs'  150           max inter-fixation gap kept inside a dwell
%     'Windows'        [500 750 1000 1500]   candidate window lengths (ms)
%     'Plot'           true
%     'OutDir'         ''
%
%   OUTPUT R: per-dwell arrays (dur, nfix, isFace, subj, movie) + tables.

if nargin<1||isempty(faceDir), faceDir='D:\Data\eyetracking_data\face_fix'; end
ip=inputParser;
ip.addParameter('Block',2); ip.addParameter('Movies',[1 2 3]); ip.addParameter('Subjects',{});
ip.addParameter('RequireInMovie',true); ip.addParameter('AmbiguousMode','face');
ip.addParameter('DwellRadiusPx',120); ip.addParameter('DwellMaxGapMs',150);
ip.addParameter('Windows',[500 750 1000 1500]); ip.addParameter('Plot',true); ip.addParameter('OutDir','');
ip.parse(varargin{:}); opt=ip.Results; B=opt.Block;

files=dir(fullfile(faceDir,sprintf('*_movie_block_%d_movie_*_face.csv',B)));
assert(~isempty(files),'No block-%d *_face.csv in %s',B,faceDir);
subsWant=cellstr(string(opt.Subjects));
rad=opt.DwellRadiusPx; maxGap=opt.DwellMaxGapMs;

% per-dwell accumulators
dDur=[]; dNfix=[]; dFace=logical([]); dSubj={}; dMov=[];
% per-fixation duration (for the single-fixation comparison)
fDurAll=[]; fFaceAll=logical([]);

for i=1:numel(files)
    nm=files(i).name;
    tM=regexp(nm,sprintf('movie_block_%d_movie_(\\d+)_face',B),'tokens','once'); if isempty(tM), continue; end
    m=str2double(tM{1}); if ~ismember(m,opt.Movies), continue; end
    tS=regexp(nm,'^(NY\d+)','tokens','once'); sID=''; if ~isempty(tS), sID=tS{1}; end
    if ~isempty(subsWant) && ~ismember(sID,subsWant), continue; end

    F=readtable(fullfile(files(i).folder,nm)); vn=F.Properties.VariableNames;
    if ~all(ismember({'onset_s','dur_ms','x','y','on_face','start_tobii_us'},vn))
        warning('faceDwellReport:cols','skip %s (missing columns)',nm); continue; end
    [~,ord]=sort(double(F.start_tobii_us)); F=F(ord,:);
    n=height(F);
    onf=logical(F.on_face); amb=false(n,1); if ismember('ambiguous',vn), amb=logical(F.ambiguous); end
    switch lower(opt.AmbiguousMode)
        case 'strict', isF=onf&~amb; isN=~onf&~amb;
        otherwise,     isF=onf|amb;  isN=~onf&~amb;
    end
    keep=true(n,1);
    if opt.RequireInMovie
        if ismember('in_movie',vn),      keep=keep&logical(F.in_movie); end
        if ismember('in_movie_area',vn), keep=keep&logical(F.in_movie_area); end
    end
    keep=keep&(isF|isN);
    ki=find(keep);
    if numel(ki)<2, continue; end
    on=F.onset_s(ki)*1000; du=F.dur_ms(ki); xx=F.x(ki); yy=F.y(ki);
    lab=double(isF(ki));                                   % 1 face, 0 non (kept are face or non)
    fDurAll=[fDurAll; du]; fFaceAll=[fFaceAll; logical(lab)]; %#ok<AGROW>

    % ---- group consecutive kept fixations into dwells ----
    k=1; N=numel(ki);
    while k<=N
        j=k;
        while j+1<=N
            gap = on(j+1) - (on(j)+du(j));                 % ms between offset and next onset
            near = hypot(xx(j+1)-xx(j), yy(j+1)-yy(j)) <= rad;
            if lab(j+1)==lab(k) && near && gap>=0 && gap<=maxGap, j=j+1; else, break; end
        end
        span = (on(j)+du(j)) - on(k);                      % first onset -> last offset (ms)
        dDur(end+1,1)=span; dNfix(end+1,1)=j-k+1; dFace(end+1,1)=lab(k)==1; %#ok<AGROW>
        dSubj{end+1,1}=sID; dMov(end+1,1)=m; %#ok<AGROW>
        k=j+1;
    end
end
assert(~isempty(dDur),'no dwells built (check faceDir / Subjects / Movies)');

dF=dDur(dFace); dN=dDur(~dFace);
q=@(x,p) pctl(x,p);

fprintf('\n=== dwell structure | block %d | movies %s | radius %d px, maxgap %d ms ===\n',B,mat2str(opt.Movies),rad,maxGap);
fprintf('fixations kept: %d   dwells: %d   (%.1f%% of dwells are multi-fixation)\n', ...
    numel(fDurAll), numel(dDur), 100*mean(dNfix>1));
fprintf('%% of fixations that belong to a multi-fixation dwell: %.1f%%\n', 100*sum(dNfix(dNfix>1))/numel(fDurAll));
fprintf('fixations per dwell: median %d  IQR[%d-%d]  max %d\n', round(median(dNfix)),round(q(dNfix,25)),round(q(dNfix,75)),max(dNfix));
fprintf('single fixation duration : median %.0f ms\n', median(fDurAll));
fprintf('dwell duration (all)     : median %.0f ms  IQR[%.0f-%.0f]\n', median(dDur),q(dDur,25),q(dDur,75));
fprintf('  face  dwells n=%5d : median %.0f ms  median %d fix\n', numel(dF),median(dF),round(median(dNfix(dFace))));
fprintf('  non   dwells n=%5d : median %.0f ms  median %d fix\n', numel(dN),median(dN),round(median(dNfix(~dFace))));

W=opt.Windows(:);
tbl=table(W, ...
    arrayfun(@(w) 100*mean(dF>=w),W), arrayfun(@(w) sum(dF>=w),W), ...
    arrayfun(@(w) 100*mean(dN>=w),W), arrayfun(@(w) sum(dN>=w),W), ...
    arrayfun(@(w) 100*mean(fDurAll>=w),W), ...
    'VariableNames',{'window_ms','pct_faceDwell_ge','n_faceDwell_ge','pct_nonDwell_ge','n_nonDwell_ge','pct_singleFix_ge'});
fprintf('\nusable windows: %% and N of DWELLS reaching each length (vs single fixations):\n'); disp(tbl);

us=unique(dSubj); fprintf('per-subject (dwell median ms | median fix/dwell | n face dwells >=500ms):\n');
for s=1:numel(us)
    ms=strcmp(dSubj,us{s}); mf=ms&dFace;
    fprintf('  %-7s dwells=%4d  med %.0f ms  %d fix  | face dwells>=500ms: %d\n', us{s}, sum(ms), ...
        median(dDur(ms)), round(median(dNfix(ms))), sum(dDur(mf)>=500));
end

if opt.Plot
    TEAL=[14 124 134]/255; GREY=[120 130 140]/255; MUT=[81 96 107]/255; AMB=[217 138 22]/255;
    fig=figure('Color','w','Position',[50 50 1300 430]);
    tl=tiledlayout(fig,1,3,'Padding','compact','TileSpacing','compact');
    ax1=nexttile(tl); hold(ax1,'on'); e=0:100:3000;
    histogram(ax1,dN,e,'Normalization','probability','FaceColor',GREY,'EdgeColor','none','FaceAlpha',.55);
    histogram(ax1,dF,e,'Normalization','probability','FaceColor',TEAL,'EdgeColor','none','FaceAlpha',.55);
    for w=opt.Windows(:)', xline(ax1,w,':','Color',AMB,'LineWidth',1,'HandleVisibility','off'); end
    xline(ax1,median(fDurAll),'--','Color',MUT,'LineWidth',1.2,'HandleVisibility','off');
    xlabel(ax1,'dwell duration (ms)'); ylabel(ax1,'probability'); xlim(ax1,[0 3000]);
    legend(ax1,{'non-face','face'},'Box','off'); title(ax1,'dwell duration (dashed = single-fix median)'); box(ax1,'off');

    ax2=nexttile(tl); hold(ax2,'on'); edges=0.5:1:8.5; ctr=1:8;
    hf=histcounts(min(dNfix(dFace),8),edges,'Normalization','probability');
    hn=histcounts(min(dNfix(~dFace),8),edges,'Normalization','probability');
    bar(ax2,ctr-0.18,hn,0.36,'FaceColor',GREY,'EdgeColor','none');
    bar(ax2,ctr+0.18,hf,0.36,'FaceColor',TEAL,'EdgeColor','none');
    xlabel(ax2,'fixations per dwell (8+ merged)'); ylabel(ax2,'probability'); xlim(ax2,[0.4 8.6]);
    legend(ax2,{'non-face','face'},'Box','off'); title(ax2,'how many fixations per bout'); box(ax2,'off');

    ax3=nexttile(tl); hold(ax3,'on'); Wg=0:20:3000;
    plot(ax3,Wg,100*arrayfun(@(w) mean(dN>=w),Wg),'Color',GREY,'LineWidth',1.8);
    plot(ax3,Wg,100*arrayfun(@(w) mean(dF>=w),Wg),'Color',TEAL,'LineWidth',1.8);
    plot(ax3,Wg,100*arrayfun(@(w) mean(fDurAll>=w),Wg),'--','Color',MUT,'LineWidth',1.4);
    for w=opt.Windows(:)', xline(ax3,w,':','Color',AMB,'LineWidth',1,'HandleVisibility','off'); end
    xlabel(ax3,'window length W (ms)'); ylabel(ax3,'% reaching \geq W'); xlim(ax3,[0 3000]); ylim(ax3,[0 100]);
    legend(ax3,{'non-face dwell','face dwell','single fixation'},'Box','off'); title(ax3,'usable windows: dwell vs fixation'); box(ax3,'off');

    title(tl,sprintf('Gaze-bout (dwell) structure - block %d: %d dwells from %d fixations',B,numel(dDur),numel(fDurAll)),'Interpreter','none');
    if ~isempty(opt.OutDir)
        if ~exist(opt.OutDir,'dir'), mkdir(opt.OutDir); end
        exportgraphics(fig,fullfile(opt.OutDir,sprintf('dwell_report_b%d.png',B)),'Resolution',170);
    end
end

R=struct('dwellDur',dDur,'dwellNfix',dNfix,'isFace',dFace,'subj',{dSubj},'movie',dMov, ...
    'fixDur',fDurAll,'table',tbl,'radiusPx',rad,'maxGapMs',maxGap,'block',B);
end

% =========================================================================
function v=pctl(x,p)
x=sort(x(:)); n=numel(x);
if n==0, v=NaN; return; end
if n==1, v=x(1); return; end
v=interp1((0.5:n-0.5)/n,x,p/100,'linear','extrap');
end
