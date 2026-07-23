function R = amyFusCoupling(subID, block, movies, varargin)
%AMYFUSCOUPLING  Amygdala-fusiform coupling, face vs non-face, in free viewing.
%
%   R = amyFusCoupling('NY960', 2, [1 2 3], 'Coupling','ampamp', 'Epoch','dwell')
%
%   Two coupling measures and two epoching schemes:
%
%   Coupling
%     'pac'    amygdala low-frequency PHASE -> fusiform high-gamma AMPLITUDE
%              (Tort modulation index; comodulogram + focused theta->HGA test).
%              Needs the phase to complete cycles within an epoch, so it is
%              cycle-starved on short fixations (see the duration analysis).
%     'ampamp' amygdala high-gamma AMPLITUDE co-fluctuation with fusiform
%              high-gamma AMPLITUDE (Pearson r of the two HGA envelopes). No
%              low-frequency phase, so it works on short segments. This is the
%              measure to use when fixations are ~1 theta cycle.
%
%   Epoch
%     'fixation'  each fixation is its own epoch (onset -> next saccade).
%     'dwell'     consecutive same-condition fixations whose gaze stays within
%                 DwellRadiusPx (a gaze BOUT on the same area) are merged into
%                 one longer epoch spanning first onset -> last offset. This is
%                 the naturalistic analogue of a sustained-stimulus block and
%                 gives low-frequency measures enough time to breathe.
%
%   Face vs non-face epochs are DURATION-MATCHED within subject before coupling,
%   and significance is a fixation/dwell-label permutation test. Referencing is
%   bipolar by default ('Referencing','wmref' for white matter).
%
%   Requires: ieeg_common, ieeg_reref, loadMovieWindow, tobiiToEDF,
%   selectContactsByAnatomy, matchRerefLabels, pacTortMI, matchByDuration.
%
%   KEY OPTIONS (defaults)
%     'Coupling'      'pac'          'pac' | 'ampamp'
%     'Epoch'         'fixation'     'fixation' | 'dwell'
%     'DwellRadiusPx' 120            max gaze shift between fixations in a dwell
%     'DwellMaxGapMs' 150            max inter-fixation gap kept inside a dwell
%     'Referencing'   'bipolar'      'bipolar' | 'wmref'
%     'PhaseBands'    [2 4;4 6;6 8;8 10;10 13;13 16]   (pac comodulogram)
%     'AmpBands'      [30 50;50 70;70 100;100 150]     (pac comodulogram)
%     'ThetaBand'     [4 8]          focused pac phase band
%     'HgaBand'       [70 150]       high-gamma amplitude band (both measures)
%     'AmbiguousMode' 'face'         'face' | 'exclude' | 'nonface'
%     'RequireInMovie' true
%     'CapMs'         Inf            cap each epoch window (ms)
%     'MinFixMs'      60             skip fixations shorter than this
%     'MatchBins'     8              duration-match quantile bins
%     'MatchSeed'     1
%     'nPerm'         500
%     'PacNbins'      18
%     'FixOnsetShiftEyeSamples' 0
%     'EyeTrackerFsHz' 120
%     'ApplyNotch'    true
%     'Plot'          true
%     'OutDir'        'D:\Data\eyetracking_data\ieeg_coupling'
%     'BaseDir'/'CoordDir'/'FaceDir'/'FixDir'/'TimesDir' as in the pipeline

ip = inputParser;
ip.addParameter('Coupling','pac');
ip.addParameter('Epoch','fixation');
ip.addParameter('DwellRadiusPx',120);
ip.addParameter('DwellMaxGapMs',150);
ip.addParameter('Referencing','bipolar');
ip.addParameter('PhaseBands',[2 4;4 6;6 8;8 10;10 13;13 16]);
ip.addParameter('AmpBands',[30 50;50 70;70 100;100 150]);
ip.addParameter('ThetaBand',[4 8]);
ip.addParameter('HgaBand',[70 150]);
ip.addParameter('AmbiguousMode','face');
ip.addParameter('RequireInMovie',true);
ip.addParameter('CapMs',Inf);
ip.addParameter('MinFixMs',60);
ip.addParameter('MatchBins',8);
ip.addParameter('MatchSeed',1);
ip.addParameter('nPerm',500);
ip.addParameter('PacNbins',18);
ip.addParameter('FixOnsetShiftEyeSamples',0);
ip.addParameter('EyeTrackerFsHz',120);
ip.addParameter('ApplyNotch',true);
ip.addParameter('Plot',true);
ip.addParameter('OutDir','D:\Data\eyetracking_data\ieeg_coupling');
ip.addParameter('BaseDir','');
ip.addParameter('CoordDir','D:\Data\eyetracking_data\dk_d3_T1-based');
ip.addParameter('FaceDir','D:\Data\eyetracking_data\face_fix');
ip.addParameter('FixDir','D:\Data\eyetracking_data\sac_fix');
ip.addParameter('TimesDir','D:\Data\eyetracking_data\natus_triggers');
ip.parse(varargin{:}); opt = ip.Results;
if nargin<2||isempty(block), block=2; end
if nargin<3||isempty(movies), movies=[1 2 3]; end
isPac = strcmpi(opt.Coupling,'pac');
isDwell = strcmpi(opt.Epoch,'dwell');

if isempty(opt.BaseDir)
    if ispc, opt.BaseDir='\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
    else,    opt.BaseDir='/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning'; end
end
coordFile = fullfile(opt.CoordDir, subID, 'coordinates.csv');
%taskDir   = fullfile(opt.BaseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
taskDir   = fullfile(opt.BaseDir, subID, 'tasks', sprintf('%s_FilmFest_Block1-ECoG', subID));
ref = lower(opt.Referencing);
nPb = size(opt.PhaseBands,1); nAb = size(opt.AmpBands,1);

phCell = repmat({{}},1,nPb);  amCell = repmat({{}},1,nAb);
phtCell = {}; amhCell = {}; amgCell = {}; sfixCell = {};
epDur = []; epLab = []; epNfix = []; epMov = [];
amyLab = {}; fusLab = {}; wmRefMap = {}; epId = 0;

for mi = 1:numel(movies)
    mv = movies(mi);
    [startSec, endSec] = loadMovieWindow(opt.TimesDir, subID, block, mv);
    % edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block%d.EDF', subID, block));
    edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block1&2.EDF', subID));
    if exist(edfPath,'file')~=2
        h = dir(fullfile(taskDir,'**','*.EDF')); if isempty(h), warning('no EDF'); continue; end
        edfPath = fullfile(h(1).folder, h(1).name);
    end
    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1.5, 'ApplyNotch', opt.ApplyNotch);
    fs = D.fs;
    if strcmp(ref,'wmref')
        if isempty(wmRefMap), wmRefMap = buildWmRefMap(coordFile,'Labels',D.labels,'Verbose',false); end
        [data,labels] = ieeg_reref(D.data, D.labels, 'wmref', wmRefMap);
    else
        [data,labels] = ieeg_reref(D.data, D.labels, 'bipolar');
    end
    amyRaw = selectContactsByAnatomy(coordFile, {'AMY'}, 'Hemisphere','both','Verbose',false);
    fusRaw = selectContactsByAnatomy(coordFile, {'FUS'}, 'Hemisphere','both','Verbose',false);
    [amyIdx, aLab] = matchRerefLabels(labels, amyRaw, ref);
    [fusIdx, fLab] = matchRerefLabels(labels, fusRaw, ref);
    assert(~isempty(amyIdx)&&~isempty(fusIdx), '%s: need both amygdala and fusiform contacts', subID);
    if isempty(amyLab), amyLab=aLab; fusLab=fLab;
    else, assert(isequal(aLab,amyLab)&&isequal(fLab,fusLab),'contact set changed across movies'); end
    nA = numel(amyIdx); nF = numel(fusIdx); T = size(data,2);

    % continuous signals
    PHt=zeros(nA,T); AMh=zeros(nF,T); AMg=zeros(nA,T);
    for a=1:nA, AMg(a,:)=filtHil(data(amyIdx(a),:),fs,opt.HgaBand,'amp'); end
    for f=1:nF, AMh(f,:)=filtHil(data(fusIdx(f),:),fs,opt.HgaBand,'amp'); end
    if isPac
        for a=1:nA, PHt(a,:)=filtHil(data(amyIdx(a),:),fs,opt.ThetaBand,'phase'); end
        PHb=cell(1,nPb); for b=1:nPb, PHb{b}=zeros(nA,T); for a=1:nA, PHb{b}(a,:)=filtHil(data(amyIdx(a),:),fs,opt.PhaseBands(b,:),'phase'); end, end
        AMb=cell(1,nAb); for b=1:nAb, AMb{b}=zeros(nF,T); for f=1:nF, AMb{b}(f,:)=filtHil(data(fusIdx(f),:),fs,opt.AmpBands(b,:),'amp'); end, end
    end

    % fixations (same alignment as the cascade)
    F = readtable(fullfile(opt.FaceDir, sprintf('%s_movie_block_%d_movie_%d_face.csv', subID, block, mv)));
    [~,ord]=sort(double(F.start_tobii_us)); F=F(ord,:);
    onF=logical(F.on_face); amb=logical(F.ambiguous); keepF=true(height(F),1);
    switch lower(opt.AmbiguousMode)
        case 'exclude', keepF=keepF & ~amb; case 'face', onF(amb)=true; case 'nonface', onF(amb)=false;
    end
    if opt.RequireInMovie
        if ismember('in_movie',F.Properties.VariableNames),      keepF=keepF & logical(F.in_movie); end
        if ismember('in_movie_area',F.Properties.VariableNames), keepF=keepF & logical(F.in_movie_area); end
    end
    tUs=double(F.start_tobii_us); onsetTobiiUs=median(tUs - F.onset_s*1e6);
    edfSec=tobiiToEDF(tUs, startSec, onsetTobiiUs, fs);
    shiftS=round(opt.FixOnsetShiftEyeSamples*(fs/opt.EyeTrackerFsHz));
    onS=round((edfSec - D.t(1))*fs)+1+shiftS;
    durS=round(double(F.dur_ms)/1000*fs);
    if isfinite(opt.CapMs), durS=min(durS, round(opt.CapMs/1000*fs)); end

    % valid fixation list (in-movie, long enough, in range)
    val = keepF & F.dur_ms>=opt.MinFixMs & onS>=1 & (onS+durS-1)<=T & durS>0;
    vi = find(val);
    fo=onS(vi); fd=durS(vi); fl=double(onF(vi)); fx=double(F.x(vi)); fy=double(F.y(vi));

    % ---- build epochs: fixation or dwell ----
    ep = struct('s0',{},'s1',{},'lab',{},'nfix',{});
    if ~isDwell
        for k=1:numel(vi), ep(end+1)=struct('s0',fo(k),'s1',fo(k)+fd(k)-1,'lab',fl(k),'nfix',1); end %#ok<AGROW>
    else
        radius=opt.DwellRadiusPx; maxGap=round(opt.DwellMaxGapMs/1000*fs);
        k=1; n=numel(vi);
        while k<=n
            j=k;
            while j+1<=n
                gap = fo(j+1) - (fo(j)+fd(j));                 % samples between offset and next onset
                near = hypot(fx(j+1)-fx(j), fy(j+1)-fy(j)) <= radius;
                if fl(j+1)==fl(k) && near && gap>=0 && gap<=maxGap, j=j+1; else, break; end
            end
            ep(end+1)=struct('s0',fo(k),'s1',fo(j)+fd(j)-1,'lab',fl(k),'nfix',j-k+1); %#ok<AGROW>
            k=j+1;
        end
    end

    % ---- extract samples per epoch into pools ----
    for e=1:numel(ep)
        s0=ep(e).s0; s1=min(ep(e).s1,T); if s1<=s0, continue; end
        seg=s0:s1; epId=epId+1;
        phtCell{end+1}=PHt(:,seg); amhCell{end+1}=AMh(:,seg); amgCell{end+1}=AMg(:,seg); %#ok<AGROW>
        sfixCell{end+1}=epId*ones(1,numel(seg)); %#ok<AGROW>
        if isPac, for b=1:nPb, phCell{b}{end+1}=PHb{b}(:,seg); end; for b=1:nAb, amCell{b}{end+1}=AMb{b}(:,seg); end; end
        epDur(end+1,1)=(numel(seg)/fs)*1000; epLab(end+1,1)=ep(e).lab; epNfix(end+1,1)=ep(e).nfix; epMov(end+1,1)=mv; %#ok<AGROW>
    end
    clear data PHt AMh AMg PHb AMb D
end
assert(epId>0,'no usable epochs');

PHt=[phtCell{:}]; AMh=[amhCell{:}]; AMg=[amgCell{:}]; sfix=[sfixCell{:}];
nA=size(AMg,1); nF=size(AMh,1);

% ---- epoch stats ----
fprintf('\n%s | %s coupling | %s epochs | %s ref | %d amygdala x %d fusiform\n', ...
    subID, opt.Coupling, opt.Epoch, ref, nA, nF);
if isDwell
    fprintf('dwells: %d (%.0f%% multi-fixation) | median %.0f ms, %d fixations | vs single-fix median would be ~250 ms\n', ...
        epId, 100*mean(epNfix>1), median(epDur), round(median(epNfix)));
end

% ---- duration-match within subject ----
[keepFace,keepNon,mInfo] = matchByDuration(epDur, epLab==1, epLab==0, 'NBins',opt.MatchBins,'Seed',opt.MatchSeed);
fprintf('matched: %d face / %d non epochs (median %.0f vs %.0f ms)\n', mInfo.nFace,mInfo.nNon,mInfo.medFace,mInfo.medNon);
faceEp=find(keepFace); nonEp=find(keepNon);
faceSamp=ismember(sfix,faceEp); nonSamp=ismember(sfix,nonEp);
matched=keepFace|keepNon; me=find(matched); labME=epLab(me);
pos=zeros(max(me),1); pos(me)=1:numel(me); mSamp=matched(sfix);
posS=pos(sfix(mSamp)); rng(opt.MatchSeed); nP=opt.nPerm;

if strcmpi(opt.Coupling,'ampamp')
    % ---- amplitude-amplitude coupling: corr(amyHGA, fusHGA) ----
    AMgM=AMg(:,mSamp); AMhM=AMh(:,mSamp);
    rF=nan(nA,nF); rN=nan(nA,nF); dObs=nan(nA,nF);
    for a=1:nA, for f=1:nF
        rF(a,f)=corrPooled(AMg(a,faceSamp), AMh(f,faceSamp));
        rN(a,f)=corrPooled(AMg(a,nonSamp),  AMh(f,nonSamp));
        dObs(a,f)=rF(a,f)-rN(a,f);
    end, end
    dNull=nan(nA,nF,nP);
    for p=1:nP
        ls=labME(randperm(numel(labME))); lsS=ls(posS);
        for a=1:nA, for f=1:nF
            dNull(a,f,p)=corrPooled(AMgM(a,lsS==1),AMhM(f,lsS==1)) - corrPooled(AMgM(a,lsS==0),AMhM(f,lsS==0));
        end, end
    end
    pP=nan(nA,nF);
    for a=1:nA, for f=1:nF, pP(a,f)=(1+sum(abs(squeeze(dNull(a,f,:)))>=abs(dObs(a,f))))/(nP+1); end, end
    fprintf('\n=== amygdala-HGA vs fusiform-HGA amplitude coupling (Pearson r) ===\n');
    fprintf('%-14s %-14s  r_face  r_non   diff     p_perm\n','amygdala','fusiform');
    for a=1:nA, for f=1:nF
        st=''; if pP(a,f)<0.05, st='  *'; end
        fprintf('%-14s %-14s  %+.3f  %+.3f  %+.3f  %.3f%s\n', amyLab{a},fusLab{f},rF(a,f),rN(a,f),dObs(a,f),pP(a,f),st);
    end, end
    R=struct('subID',subID,'coupling','ampamp','epoch',opt.Epoch,'referencing',ref, ...
        'amyLab',{amyLab},'fusLab',{fusLab},'rFace',rF,'rNon',rN,'dObs',dObs,'pPerm',pP, ...
        'nFace',mInfo.nFace,'nNon',mInfo.nNon,'epNfix',epNfix,'epDur',epDur);
    if opt.Plot, plotBars(amyLab,fusLab,rF,rN,pP,subID,opt,ref,'amp-amp r'); end
    return
end

% ---- PAC (comodulogram + focused theta->HGA + permutation) ----
MIf=nan(nA,nF); MIn=nan(nA,nF);
PHtM=PHt(:,mSamp); AMhM=AMh(:,mSamp);
for a=1:nA, for f=1:nF
    MIf(a,f)=pacTortMI(PHtM(a,labME(posS)==1),AMhM(f,labME(posS)==1),opt.PacNbins);
    MIn(a,f)=pacTortMI(PHtM(a,labME(posS)==0),AMhM(f,labME(posS)==0),opt.PacNbins);
end, end
dObs=MIf-MIn; dNull=nan(nA,nF,nP);
for p=1:nP
    ls=labME(randperm(numel(labME))); lsS=ls(posS);
    for a=1:nA, for f=1:nF
        dNull(a,f,p)=pacTortMI(PHtM(a,lsS==1),AMhM(f,lsS==1),opt.PacNbins)-pacTortMI(PHtM(a,lsS==0),AMhM(f,lsS==0),opt.PacNbins);
    end, end
end
pP=nan(nA,nF); for a=1:nA, for f=1:nF, pP(a,f)=(1+sum(abs(squeeze(dNull(a,f,:)))>=abs(dObs(a,f))))/(nP+1); end, end
PH=cell(1,nPb); for b=1:nPb, PH{b}=[phCell{b}{:}]; end
AM=cell(1,nAb); for b=1:nAb, AM{b}=[amCell{b}{:}]; end
MIfC=nan(nA,nF,nPb,nAb); MInC=nan(nA,nF,nPb,nAb);
for a=1:nA, for f=1:nF, for pb=1:nPb, for ab=1:nAb
    MIfC(a,f,pb,ab)=pacTortMI(PH{pb}(a,faceSamp),AM{ab}(f,faceSamp),opt.PacNbins);
    MInC(a,f,pb,ab)=pacTortMI(PH{pb}(a,nonSamp), AM{ab}(f,nonSamp), opt.PacNbins);
end, end, end, end
fprintf('\n=== theta(%g-%g) -> HGA(%g-%g) modulation index ===\n',opt.ThetaBand,opt.HgaBand);
fprintf('%-14s %-14s  MIface   MInon   diff     p_perm\n','amygdala','fusiform');
for a=1:nA, for f=1:nF
    st=''; if pP(a,f)<0.05, st='  *'; end
    fprintf('%-14s %-14s  %.2e  %.2e  %+.2e  %.3f%s\n',amyLab{a},fusLab{f},MIf(a,f),MIn(a,f),dObs(a,f),pP(a,f),st);
end, end
R=struct('subID',subID,'coupling','pac','epoch',opt.Epoch,'referencing',ref,'amyLab',{amyLab},'fusLab',{fusLab}, ...
    'phaseBands',opt.PhaseBands,'ampBands',opt.AmpBands,'MIface',MIfC,'MInon',MInC, ...
    'MIf',MIf,'MIn',MIn,'dObs',dObs,'pPerm',pP,'nFace',mInfo.nFace,'nNon',mInfo.nNon,'epNfix',epNfix,'epDur',epDur);
if opt.Plot
    if ~exist(opt.OutDir,'dir'), mkdir(opt.OutDir); end
    pf=mean(opt.PhaseBands,2); af=mean(opt.AmpBands,2);
    [~,best]=max(MIf(:)); [ba,bf]=ind2sub([nA nF],best);
    fig=figure('Color','w','Position',[60 60 1200 430]);
    tl=tiledlayout(fig,1,3,'Padding','compact','TileSpacing','compact');
    maps={squeeze(MIfC(ba,bf,:,:)),'face'; squeeze(MInC(ba,bf,:,:)),'non-face'; squeeze(MIfC(ba,bf,:,:))-squeeze(MInC(ba,bf,:,:)),'face - non'};
    cl=max(abs([maps{1,1}(:);maps{2,1}(:)]),[],'omitnan'); if ~(cl>0)||isnan(cl), cl=1; end
    for k=1:3
        ax=nexttile(tl); imagesc(ax,pf,af,maps{k,1}'); set(ax,'YDir','normal');
        xlabel(ax,'amygdala phase freq (Hz)'); ylabel(ax,'fusiform amp freq (Hz)'); title(ax,maps{k,2});
        if k<3, set(ax,'CLim',[0 cl]); colormap(ax,parula);
        else, dm=max(abs(maps{3,1}(:)),[],'omitnan'); if ~(dm>0), dm=1; end; set(ax,'CLim',[-dm dm]); colormap(ax,bluewhitered()); end
        colorbar(ax);
    end
    title(tl,sprintf('%s  %s->%s comodulogram (%s, %s, %d/%d)',subID,amyLab{ba},fusLab{bf},ref,opt.Epoch,mInfo.nFace,mInfo.nNon),'Interpreter','none');
    exportgraphics(fig,fullfile(opt.OutDir,sprintf('%s_b%d_amyfus_comod_%s_%s.png',subID,block,ref,opt.Epoch)),'Resolution',170);
end
end

% =========================================================================
function y = filtHil(sig, fs, band, mode)
lo=band(1); hi=band(2);
ord=max(round(3*fs/lo),round(0.1*fs)); if mod(ord,2)==1, ord=ord+1; end
x=double(sig(:)).'; x(~isfinite(x))=0;
h=hilbert(filtfilt(fir1(ord,[lo hi]/(fs/2)),1,x));
if strcmpi(mode,'phase'), y=angle(h); else, y=abs(h); end
end
% =========================================================================
function r = corrPooled(x,y)
x=x(:); y=y(:); ok=isfinite(x)&isfinite(y); x=x(ok); y=y(ok);
if numel(x)<50, r=NaN; return; end
x=x-mean(x); y=y-mean(y); d=sqrt(sum(x.^2)*sum(y.^2));
if d<=0, r=NaN; else, r=sum(x.*y)/d; end
end
% =========================================================================
function plotBars(amyLab,fusLab,rF,rN,pP,subID,opt,ref,ttl)
if ~exist(opt.OutDir,'dir'), mkdir(opt.OutDir); end
nA=numel(amyLab); nF=numel(fusLab); pairs=nA*nF;
lbl=cell(1,pairs); vF=zeros(1,pairs); vN=zeros(1,pairs); sig=false(1,pairs); k=0;
for a=1:nA, for f=1:nF, k=k+1; lbl{k}=sprintf('%s/%s',amyLab{a},fusLab{f}); vF(k)=rF(a,f); vN(k)=rN(a,f); sig(k)=pP(a,f)<0.05; end, end
fig=figure('Color','w','Position',[60 60 max(700,60*pairs) 420]);
b=bar([vN;vF]','grouped'); b(1).FaceColor=[.55 .58 .6]; b(2).FaceColor=[14 124 134]/255;
set(gca,'XTick',1:pairs,'XTickLabel',lbl,'XTickLabelRotation',60,'FontName','Arial');
legend({'non-face','face'},'Box','off','Location','best'); ylabel(ttl); box off
hold on; yl=ylim; for k=find(sig), text(k,yl(2)*0.92,'*','FontSize',16,'HorizontalAlignment','center'); end
title(sprintf('%s  amygdala-fusiform %s  (%s, %s)',subID,ttl,ref,opt.Epoch),'Interpreter','none');
exportgraphics(fig,fullfile(opt.OutDir,sprintf('%s_amyfus_ampamp_%s_%s.png',subID,ref,opt.Epoch)),'Resolution',170);
end
% =========================================================================
function m = bluewhitered()
n=32;
bot=[linspace(0,1,n)',linspace(0,1,n)',linspace(1,1,n)'];
top=[linspace(1,1,n)',linspace(0,1,n)',linspace(0,1,n)'];
m=[bot; flipud(top)];
end
