%% HGA face vs non-face from PRE-EXTRACTED data (no EDF)
%
%  For participants who have extracted HGA (<sub>_ecog_block<B>_movie<M>.mat)
%  rather than an EDF, this computes the fixation-onset HGA contrast between
%  on-face and non-face fixations, for shanks A-F.
%
%  Extracted file (per movie) contains:
%    HGA          : nChan x nTime  (high-gamma already computed, my_hga recipe)
%    epoch        : FieldTrip struct; epoch.time{1} is MOVIE-RELATIVE (t=0 =
%                   movie onset, ~5 s pad each side); epoch.label lists channels
%    HGA has ONE FEWER row than epoch.label (last channel dropped) -> HGA rows
%    correspond to epoch.label(1:size(HGA,1)). A self-check verifies this.
%
%  Fixation labels come from the new pipeline's _face.csv (on_face, ambiguous,
%  in_movie, onset_s = movie-relative fixation onset). Ambiguous excluded.
%
%  Because both clocks are movie-relative, fixation onset_s indexes directly
%  into epoch.time -- no EDF, no trigger file, no Tobii->EDF mapping needed.
%
%  Outputs per subject: per-channel mean+/-SEM (face vs non-face) with cluster-
%  permutation significance, and a grand-average figure.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Settings -----------------------------------------------------------------
subjects    = {'NY945'};
% Restrict to specific blocks/movies, or leave empty [] for ALL (pooled).
% e.g. blocksToRun = 1; moviesToRun = 2;  runs only block 1 movie 2.
% e.g. blocksToRun = [1 2]; moviesToRun = [];  runs all movies in blocks 1 & 2.
blocksToRun = [];                 % [] = all blocks
moviesToRun = [];                 % [] = all movies
shanks      = {'A','B','C','D','E','F'};   % base letters; primes auto-included
epochWindow = [-0.4 0.6];         % s around fixation onset
baselineWin = [-0.2 -0.05];       % s, pre-fixation baseline
ambiguousMode = 'exclude';        % how to treat borderline (ambiguous) fixations:
                                  %   'exclude' = drop them (cleanest, default)
                                  %   'face'    = count ambiguous as ON-face
                                  %   'nonface' = count ambiguous as non-face
                                  % (ignored if the _face.csv has no 'ambiguous' column)
requireInMovie   = true;
minFixDurMs = 0;                  % drop fixations shorter than this (0 = off; ~100 recommended)
gridHz      = 256;                % resample grid for epochs (HGA is a smooth envelope)
nPerm       = 1000;              % cluster-permutation permutations (0 = skip test)
clusterAlpha= 0.05;
nPlotChannels = [];               % [] = all selected channels; or e.g. [4 5 6 10]
checkChannelDrop = true;          % verify the "last label dropped" assumption

eyeSubID    = '';                 % _face.csv id if different from ecog subID ('' = same)

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
faceDir = 'D:\Data\eyetracking_data\face_fix';    % _face.csv location
outDir  = 'D:\Data\eyetracking_data\hga_face_extracted';
if ~exist(outDir,'dir'), mkdir(outDir); end

%% Per subject --------------------------------------------------------------
for si = 1:numel(subjects)
    sub = subjects{si};
    esub = sub; if ~isempty(eyeSubID), esub = eyeSubID; end
    selTag = '';
    if ~isempty(blocksToRun), selTag = [selTag '_b' regexprep(num2str(blocksToRun),'\s+','-')]; end
    if ~isempty(moviesToRun), selTag = [selTag '_m' regexprep(num2str(moviesToRun),'\s+','-')]; end
    fprintf('\n===== %s =====\n', sub);

    % find extracted HGA files: <sub>_ecog_block<B>_movie<M>.mat under tasks/
    ff = dir(fullfile(baseDir, sub, 'tasks', '**', sprintf('%s_ecog_block*_movie*.mat', sub)));
    if isempty(ff), warning('No extracted files for %s — skipping.', sub); continue; end

    timeRel = epochWindow(1) : 1/gridHz : epochWindow(2);
    baseMask = timeRel >= baselineWin(1) & timeRel < baselineWin(2);
    nT = numel(timeRel);

    master = {}; selRows = []; selLabels = {};
    faceEp = zeros(0, nT, 0); nonEp = zeros(0, nT, 0);   % trials x time x chan
    nFaceMov = 0; nNonMov = 0;

    for fi = 1:numel(ff)
        fp = fullfile(ff(fi).folder, ff(fi).name);
        tok = regexp(ff(fi).name, sprintf('%s_ecog_block(\\d+)_movie(\\d+)\\.mat', sub), 'tokens','once');
        if isempty(tok), continue; end
        blk = str2double(tok{1}); mov = str2double(tok{2});
        if ~isempty(blocksToRun) && ~ismember(blk, blocksToRun), continue; end
        if ~isempty(moviesToRun) && ~ismember(mov, moviesToRun), continue; end

        Z = load(fp, 'HGA', 'epoch');
        HGA = Z.HGA; et = Z.epoch.time{1}(:)';
        labelsAll = Z.epoch.label(:);
        nHGA = size(HGA,1);
        hgaLabels = labelsAll(1:nHGA);           % last channel dropped

        % --- one-time setup on first file: channel selection + drop self-check
        if isempty(master)
            if checkChannelDrop && isfield(Z.epoch,'trial')
                tr = Z.epoch.trial{1};
                P1 = movmean(tr.^2, 41, 2);
                c_first_self = corr(HGA(1,:)',   P1(1,:)');
                c_first_next = corr(HGA(1,:)',   P1(2,:)');
                c_last_self  = corr(HGA(nHGA,:)',P1(nHGA,:)');
                c_last_off   = corr(HGA(nHGA,:)',P1(nHGA+1,:)');
                fprintf('  drop-check: HGA(1)~lbl1=%.2f (vs lbl2=%.2f), HGA(end)~lbl%d=%.2f (vs lbl%d=%.2f)\n',...
                    c_first_self, c_first_next, nHGA, c_last_self, nHGA+1, c_last_off);
                if c_last_self < c_last_off || c_first_self < c_first_next
                    warning(['Channel-drop self-check suggests HGA rows may NOT map to ' ...
                        'epoch.label(1:end-1). Verify the extraction script before trusting labels.']);
                end
            end
            master = hgaLabels;
            [selRows, selLabels] = pickShanks(hgaLabels, shanks);
            faceEp = zeros(0, nT, numel(selRows));
            nonEp  = zeros(0, nT, numel(selRows));
            fprintf('  shanks %s -> %d contacts\n', strjoin(shanks,','), numel(selRows));
        end

        % re-resolve selected rows for THIS file by label (guard against reordering)
        [tf, loc] = ismember(selLabels, hgaLabels);
        if ~all(tf), warning('  %s b%dm%d: %d selected labels missing — skipped', sub, blk, mov, sum(~tf)); continue; end
        rowsThis = loc;

        % fixations for this movie
        fcsv = fullfile(faceDir, sprintf('%s_movie_block_%d_movie_%d_face.csv', esub, blk, mov));
        if exist(fcsv,'file')~=2, warning('  no _face.csv for b%dm%d (%s)', blk, mov, fcsv); continue; end
        Fx = readtable(fcsv);
        hasAmb = ismember('ambiguous', Fx.Properties.VariableNames);
        amb = false(height(Fx),1);
        if hasAmb, amb = logical(Fx.ambiguous); end
        keep = true(height(Fx),1);
        if strcmpi(ambiguousMode,'exclude'), keep = keep & ~amb; end
        if requireInMovie && ismember('in_movie',Fx.Properties.VariableNames), keep = keep & logical(Fx.in_movie); end
        if minFixDurMs>0 && ismember('dur_ms',Fx.Properties.VariableNames), keep = keep & Fx.dur_ms>=minFixDurMs; end
        Fx = Fx(keep,:); amb = amb(keep);
        onF = logical(Fx.on_face);
        switch lower(ambiguousMode)
            case 'face',    onF = onF | amb;    % ambiguous counted as ON-face
            case 'nonface', onF = onF & ~amb;   % ambiguous counted as non-face
            % 'exclude' already removed the ambiguous fixations above
        end

        % epoch precomputed HGA at each fixation onset (movie-relative clock)
        [epF, nfF] = epochFix(HGA, et, rowsThis, Fx.onset_s(onF),  timeRel, baseMask);
        [epN, nfN] = epochFix(HGA, et, rowsThis, Fx.onset_s(~onF), timeRel, baseMask);
        faceEp = cat(1, faceEp, epF); nonEp = cat(1, nonEp, epN);
        nFaceMov = nFaceMov + nfF; nNonMov = nNonMov + nfN;
        fprintf('  b%dm%d: +%d face, +%d non-face\n', blk, mov, nfF, nfN);
    end

    nFace = size(faceEp,1); nNon = size(nonEp,1);
    fprintf('  TOTAL: %d on-face, %d non-face fixations, %d contacts\n', nFace, nNon, numel(selRows));
    if nFace < 10 || nNon < 10, warning('Too few fixations for %s — skipping plots.', sub); continue; end

    % per-channel mean/SEM + cluster test
    nChan = numel(selRows);
    res = struct('channel',{},'faceMean',{},'faceSem',{},'nonMean',{},'nonSem',{},'diff',{},'clusters',{});
    for ch = 1:nChan
        A = faceEp(:,:,ch); B = nonEp(:,:,ch);
        fM=mean(A,1,'omitnan'); fS=std(A,0,1,'omitnan')/sqrt(nFace);
        nM=mean(B,1,'omitnan'); nS=std(B,0,1,'omitnan')/sqrt(nNon);
        cl = struct('range',{},'mass',{},'p',{});
        if nPerm>0, cl = clusterPermTest(A, B, nPerm, clusterAlpha); end
        res(ch) = struct('channel',selLabels{ch},'faceMean',fM,'faceSem',fS, ...
            'nonMean',nM,'nonSem',nS,'diff',fM-nM,'clusters',cl);
    end

    plotPerShank(faceEp, nonEp, selLabels, timeRel, [sub selTag], outDir);
    plotShankChannels(res, timeRel, selLabels, [sub selTag], outDir);
    plotGrand(faceEp, nonEp, timeRel, [sub selTag], outDir);
    save(fullfile(outDir, sprintf('%s%s_hga_face_extracted.mat', sub, selTag)), ...
        'res','timeRel','selLabels','nFace','nNon','epochWindow','baselineWin');
    fprintf('  saved -> %s\n', fullfile(outDir, sprintf('%s_hga_face_extracted.mat', sub)));
end

%% ======================= local functions ================================
function [rows, labs] = pickShanks(labels, shanks)
want = upper(string(shanks(:)')); sh = strings(numel(labels),1); num = nan(numel(labels),1);
for i=1:numel(labels)
    tok = regexp(labels{i}, '^([A-Za-z]+''?)(\d+)', 'tokens','once');
    if ~isempty(tok), sh(i)=tok{1}; num(i)=str2double(tok{2}); end
end
base = erase(sh, "'"); keep = ismember(upper(base),want) & sh~="";
idx=find(keep);
T=table(sh(idx),num(idx),(idx),'VariableNames',{'sh','n','row'}); T=sortrows(T,{'sh','n'});
rows=T.row(:)'; labs=labels(T.row); labs=labs(:)';
end

function [ep, nfix] = epochFix(HGA, et, rows, onsets, timeRel, baseMask)
onsets = onsets(:)'; nfix = numel(onsets); nT = numel(timeRel);
ep = nan(nfix, nT, numel(rows));
for j = 1:nfix
    tq = onsets(j) + timeRel;
    for c = 1:numel(rows)
        y = interp1(et, HGA(rows(c),:), tq, 'linear', NaN);
        y = y - mean(y(baseMask), 'omitnan');     % baseline-correct per epoch
        ep(j,:,c) = y;
    end
end
% drop epochs that fell outside the data (all NaN on any channel)
bad = squeeze(any(all(isnan(ep),2),3));
ep(bad,:,:) = []; nfix = size(ep,1);
end

function cl = clusterPermTest(A, B, nPerm, alpha)
nA=size(A,1); nB=size(B,1); allE=[A;B];
tThr = tinv(1-alpha/2, nA+nB-2);
obs = findClusters(welchT(A,B), tThr);
if isempty(obs), cl=struct('range',{},'mass',{},'p',{}); return; end
nullMax=zeros(nPerm,1);
for p=1:nPerm
    idx=randperm(nA+nB); c=findClusters(welchT(allE(idx(1:nA),:),allE(idx(nA+1:end),:)),tThr);
    if isempty(c), nullMax(p)=0; else, nullMax(p)=max(abs([c.mass])); end
end
cl=obs; for i=1:numel(cl), cl(i).p=(sum(nullMax>=abs(cl(i).mass))+1)/(nPerm+1); end
end

function t = welchT(A,B)
mA=mean(A,1,'omitnan'); mB=mean(B,1,'omitnan');
sp=sqrt(var(A,0,1,'omitnan')/size(A,1)+var(B,0,1,'omitnan')/size(B,1));
t=(mA-mB)./sp; t(sp==0)=0;
end

function c = findClusters(t, thr)
supra=abs(t)>thr; c=struct('range',{},'mass',{},'p',{}); i=1; n=numel(t);
while i<=n
    if supra(i), j=i; while j<=n && supra(j), j=j+1; end
        c(end+1)=struct('range',[i j-1],'mass',sum(t(i:j-1)),'p',NaN); i=j; %#ok<AGROW>
    else, i=i+1; end
end
end

function plotPerShank(faceEp, nonEp, labs, tt, sub, outDir)
% Average channels within each shank, one subplot per shank. faceEp/nonEp are
% trials x time x channel; labs are the channel labels (parallel to dim 3).
sh = strings(numel(labs),1);
for i=1:numel(labs)
    tok = regexp(labs{i}, '^([A-Za-z]+''?)\d+', 'tokens','once');
    if ~isempty(tok), sh(i)=tok{1}; end
end
shanks = unique(sh(sh~=""), 'stable');
nS = numel(shanks);
nc = 2; nr = ceil(nS/nc);
fh = figure('Color','w','Position',[60 60 620*nc 230*nr], ...
    'Name', sprintf('%s HGA per shank', sub));
tl = tiledlayout(nr, nc, 'Padding','compact','TileSpacing','compact');
nFace = size(faceEp,1); nNon = size(nonEp,1);
for s = 1:nS
    ci = find(sh == shanks(s));                 % channels on this shank
    % average across channels within shank, per trial -> trials x time
    Af = mean(faceEp(:,:,ci), 3, 'omitnan');
    Bn = mean(nonEp(:,:,ci),  3, 'omitnan');
    fM = mean(Af,1,'omitnan'); fS = std(Af,0,1,'omitnan')/sqrt(nFace);
    nM = mean(Bn,1,'omitnan'); nS2 = std(Bn,0,1,'omitnan')/sqrt(nNon);
    ax = nexttile; hold(ax,'on');
    shaded(ax,tt,fM,fS,[0 0 0]);
    shaded(ax,tt,nM,nS2,[0.25 0.45 0.95]);
    hf=plot(ax,tt,fM,'k','LineWidth',1.5);
    hn=plot(ax,tt,nM,'Color',[0.25 0.45 0.95],'LineWidth',1.5);
    % cluster test on the shank-averaged contrast
    cl = clusterPermTest(Af, Bn, 1000, 0.05);
    yl=ylim(ax);
    for i=1:numel(cl)
        if cl(i).p<0.05, rr=cl(i).range; xr=tt(rr(1):rr(2));
            patch(ax,[xr fliplr(xr)],[repmat(yl(1),1,numel(xr)) repmat(yl(2),1,numel(xr))],...
                [1 .85 .2],'FaceAlpha',.3,'EdgeColor','none','HandleVisibility','off'); end
    end
    xline(ax,0,':'); yline(ax,0,':');
    title(ax, sprintf('%s  (%d contacts)', shanks(s), numel(ci)), 'Interpreter','none');
    if s==1, legend([hf hn],{'face','non-face'},'Location','best','Box','off'); end
end
xlabel(tl,'time from fixation onset (s)'); ylabel(tl,'HGA (baseline-corrected)');
title(tl, sprintf('%s — HGA per shank (channels averaged, face vs non-face)', sub), 'Interpreter','none');
exportFig(fh, fullfile(outDir, sprintf('%s_hga_face_pershank.png', sub)));
end

function plotShankChannels(res, tt, labs, sub, outDir)
% One FIGURE per shank; within it, each channel on that shank is its own
% subplot (face vs non-face, mean +/- SEM), like the NY946 per-channel layout
% but grouped and kept legible. Significant clusters shaded.
sh = strings(numel(labs),1);
for i=1:numel(labs)
    tok = regexp(labs{i}, '^([A-Za-z]+''?)\d+', 'tokens','once');
    if ~isempty(tok), sh(i)=tok{1}; end
end
shanks = unique(sh(sh~=""), 'stable');
for s = 1:numel(shanks)
    ci = find(sh == shanks(s));            % channel indices on this shank
    nch = numel(ci);
    nc = 2; nr = ceil(nch/nc);
    fh = figure('Color','w','Position',[40 40 720*nc min(260*nr,1500)], ...
        'Name', sprintf('%s shank %s channels', sub, shanks(s)));
    tl = tiledlayout(nr, nc, 'Padding','compact','TileSpacing','compact');
    for k = 1:nch
        r = res(ci(k)); ax = nexttile; hold(ax,'on');
        shaded(ax,tt,r.faceMean,r.faceSem,[0 0 0]);
        shaded(ax,tt,r.nonMean, r.nonSem, [0.25 0.45 0.95]);
        hf=plot(ax,tt,r.faceMean,'k','LineWidth',1.4);
        hn=plot(ax,tt,r.nonMean,'Color',[0.25 0.45 0.95],'LineWidth',1.4);
        yl=ylim(ax);
        for i=1:numel(r.clusters)
            if r.clusters(i).p<0.05, rr=r.clusters(i).range; xr=tt(rr(1):rr(2));
                patch(ax,[xr fliplr(xr)],[repmat(yl(1),1,numel(xr)) repmat(yl(2),1,numel(xr))],...
                    [1 .85 .2],'FaceAlpha',.3,'EdgeColor','none','HandleVisibility','off'); end
        end
        xline(ax,0,':'); yline(ax,0,':'); title(ax,r.channel,'Interpreter','none');
        if k==1, legend([hf hn],{'face','non-face'},'Location','best','Box','off'); end
    end
    xlabel(tl,'time from fixation onset (s)'); ylabel(tl,'HGA (baseline-corrected)');
    title(tl, sprintf('%s — shank %s (face vs non-face per channel)', sub, shanks(s)), 'Interpreter','none');
    safeName = regexprep(shanks(s), '[^A-Za-z0-9]', 'p');   % A' -> Ap for filename
    exportFig(fh, fullfile(outDir, sprintf('%s_hga_face_shank_%s.png', sub, safeName)));
end
end

function plotGrand(faceEp, nonEp, tt, sub, outDir)
% grand average across all selected channels and trials
fM=mean(faceEp,[1 3],'omitnan'); fS=std(mean(faceEp,3,'omitnan'),0,1,'omitnan')/sqrt(size(faceEp,1));
nM=mean(nonEp,[1 3],'omitnan');  nS=std(mean(nonEp,3,'omitnan'),0,1,'omitnan')/sqrt(size(nonEp,1));
fh=figure('Color','w','Position',[80 80 720 460],'Name',sprintf('%s grand HGA',sub)); ax=axes(fh); hold(ax,'on');
shaded(ax,tt,fM,fS,[0 0 0]); shaded(ax,tt,nM,nS,[0.25 0.45 0.95]);
plot(ax,tt,fM,'k','LineWidth',1.6); plot(ax,tt,nM,'Color',[0.25 0.45 0.95],'LineWidth',1.6);
xline(ax,0,':'); yline(ax,0,':'); legend({'face','non-face'},'Location','best','Box','off');
xlabel(ax,'time from fixation onset (s)'); ylabel(ax,'HGA (baseline-corrected)');
title(ax,sprintf('%s — grand-average HGA (mean±SEM)',sub),'Interpreter','none');
exportFig(fh, fullfile(outDir,sprintf('%s_hga_face_grand.png',sub)));
end

function shaded(ax,t,m,e,c)
t=t(:)'; m=m(:)'; e=e(:)'; f=isfinite(m)&isfinite(e); t=t(f);m=m(f);e=e(f);
if isempty(t), return; end
sc=c+(1-c)*0.7;
fill(ax,[t fliplr(t)],[m+e fliplr(m-e)],sc,'EdgeColor','none','FaceAlpha',0.25,'HandleVisibility','off');
end

function exportFig(fh,png)
try, exportgraphics(fh,png,'Resolution',150); catch, print(fh,png,'-dpng'); end
close(fh);
end
