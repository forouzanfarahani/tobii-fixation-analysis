%% Compare saccade-artifact handling, POOLED across movies within a block
%
%  Same analysis as compare_reref_ica_theta.m (saccade-locked theta power +
%  ITPC, four references: CMR / WMREF / ICA / bipolar, plus the panel-I local-
%  vs-common-mode bootstrap and the broadband+theta waveform), but POOLED over
%  all movies in a block to raise the trial count.
%
%  WHY POOL: the single-movie runs were trial-count limited. 80 saccades looked
%  like nothing; 361 showed a clear response AND a clear artifact. Same subject,
%  same shanks -- the difference was N. Pooling movies within a block fixes this.
%
%  HOW POOLING WORKS (the important part):
%    - Each movie is loaded and referenced SEPARATELY (no raw concatenation --
%      that would create join discontinuities).
%    - Each movie's saccade-locked epochs are normalized WITHIN that movie
%      (power z-scored to its own baseline; angle taken per movie).
%    - The normalized epochs are then CONCATENATED across movies along the trial
%      dimension, and the final power / ITPC / waveform averages are taken over
%      the POOLED trial set. Equal event weighting; each movie keeps its own
%      baseline. This is epoch-level pooling, which is safe.
%    - ICA is fit PER MOVIE (decomposition is movie-specific; the numerical
%      issues from concatenating movies for one big ICA are avoided). The
%      saccade components are removed within each movie before epoching.
%
%  Everything downstream (per-shank figures, bootstrap) is identical to the
%  single-movie script, just computed on pooled epochs, so the output filenames
%  use a block-level tag: <sub>_b<block>_pooled_*.
%
%  Requires: FieldTrip, BioSig. Helpers: loadMovieWindow, ieeg_common,
%  ieeg_reref, tobiiToEDF.
% -------------------------------------------------------------------------
clear; clc; close all;
rng(1);

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
moviesToPool = [];                 % [] = auto-discover all movies in the block;
                                   % or e.g. [1 2 3] to pool specific movies
shanks      = {'A'};               % shanks to SHOW (one or a few; per-shank figures)
% Per-shank white-matter contacts for the WMREF condition. Fill with this
% subject's ACTUAL WM contacts for every shank in 'shanks'. Primed shanks in
% double quotes. A shank not in the map falls back to unreferenced (guarded).
wmRef       = {'A','A9'; "A'","A'9"};    % <-- REPLACE with NY961's real WM contacts
applyNotch  = true;

% theta / wavelet
thetaBand   = [4 8];
freqRange   = [2 30];
nFreq       = 40;
nCycles     = 7;
epochWin    = [-0.5 0.5];
baselineWin = [-0.4 -0.1];
isiGate     = 0.3;                 % s; drop saccades preceded by <isiGate

% ICA (fit per movie)
icaMethod       = 'fastica';
icaNumComponent = 40;              % PCA reduction (see single-movie script notes)
sacCompThresh   = 5;
componentsToRemove = [];
maxAutoRemove   = 3;

% diagnostics
showWaveform      = true;
plotLocalVsCommon = true;
localWin          = [0.05 0.45];

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
taskDir  = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
fixDir   = 'D:\Data\eyetracking_data\sac_fix';
outDir   = 'D:\Data\eyetracking_data\ica_compare';
if ~exist(outDir,'dir'), mkdir(outDir); end

%% Discover movies in the block --------------------------------------------
if isempty(moviesToPool)
    moviesToPool = discoverMovies(timesDir, subID, block);
    assert(~isempty(moviesToPool), 'No movies found for %s block %d in %s', subID, block, timesDir);
end
fprintf('%s block %d: pooling movies %s\n', subID, block, mat2str(moviesToPool));

%% Frequency / mask setup (shared) -----------------------------------------
freqs = logspace(log10(freqRange(1)), log10(freqRange(2)), nFreq);
win   = [];   % set from first movie's fs
tt    = [];   % set from first movie's fs
thetaMask = freqs>=thetaBand(1) & freqs<=thetaBand(2);
methodNames = {'CMR','WMREF','ICA','BIP'};

%% Per-movie processing, then pool -----------------------------------------
% Accumulators, filled after we know channel list + win from the first movie.
POOL = [];              % struct: POOL.(method){kc} = [pow epochs; ...] etc.
chanList = {};
fs = [];
nSacTotal = 0;
perMovieN = zeros(1,numel(moviesToPool));

%% PASS 1: load each movie, apply CMR/WMREF/BIP, stash raw for block ICA ----
% ICA is NOT fit per movie (short movies give unstable decompositions). Instead
% we collect each movie's referenced continuous signal as a SEPARATE trial and
% fit ONE ICA at block level below -- more data for a stable fit, and no join
% discontinuities because trials are kept separate (not concatenated).
MV = {};                % per-movie payloads that survive to pass 2
for mi = 1:numel(moviesToPool)
    mv = moviesToPool(mi);
    try
        L = loadMovieData(subID, block, mv, taskDir, timesDir, fixDir, ...
            shanks, wmRef, applyNotch, thetaBand, freqs, thetaMask, nCycles, ...
            epochWin, baselineWin, isiGate);
    catch ME
        warning('Movie %d failed (%s) -- skipping.', mv, ME.message);
        continue;
    end
    if isempty(L), continue; end

    if isempty(chanList)
        chanList = L.chanList; fs = L.fs; win = L.win; tt = L.tt;
        for m = 1:numel(methodNames)
            nm = methodNames{m};
            POOL.(nm).powEp  = cell(1,numel(chanList));
            POOL.(nm).cplxEp = cell(1,numel(chanList));
        end
        POOL.bbEp = cell(1,numel(chanList));
        POOL.thEp = cell(1,numel(chanList));
    end
    % pool the non-ICA methods now (deterministic, per-movie normalization)
    for kc = 1:numel(chanList)
        for m = 1:numel(methodNames)
            nm = methodNames{m};
            if strcmp(nm,'ICA'), continue; end     % ICA filled in pass 2
            POOL.(nm).powEp{kc}  = [POOL.(nm).powEp{kc};  L.(nm).powEp{kc}];
            POOL.(nm).cplxEp{kc} = cat(1, POOL.(nm).cplxEp{kc}, L.(nm).cplxEp{kc});
        end
        POOL.bbEp{kc} = [POOL.bbEp{kc}; L.bbEp{kc}];
        POOL.thEp{kc} = [POOL.thEp{kc}; L.thEp{kc}];
    end
    perMovieN(mi) = L.nSac; nSacTotal = nSacTotal + L.nSac;
    fprintf('  movie %d: %d saccades (pool now %d)\n', mv, L.nSac, nSacTotal);
    MV{end+1} = L; %#ok<AGROW>  % keep raw (for ICA), sacSamp, labels
end
assert(~isempty(chanList), 'No movies processed successfully.');
fprintf('PASS 1 done. Pooled saccades: %d across %d movies\n', nSacTotal, numel(MV));

%% BLOCK-LEVEL ICA: one fit across all movies (movies as separate trials) ---
% Feed every movie's referenced continuous data as a separate FieldTrip trial.
% ft_componentanalysis fits ONE unmixing matrix using all movies' samples, but
% never concatenates them end-to-end, so there are no join transients. Saccade
% components are flagged ONCE (pooling all movies' saccades for the score) and
% removed from every movie.
[icaUnmix, icaBad, icaInfo] = fitBlockICA(MV, fs, win, icaMethod, icaNumComponent, ...
    sacCompThresh, componentsToRemove, maxAutoRemove, thetaBand, outDir, subID, block);

%% PASS 2: apply block ICA per movie, epoch ICA-cleaned, pool -------------
for mi = 1:numel(MV)
    L = MV{mi};
    datICA = applyICA(L.rawData, icaUnmix, icaBad);   % reconstruct without bad comps
    tt = L.win/fs; baseMask = tt>=baselineWin(1) & tt<=baselineWin(2);
    for kc = 1:numel(chanList)
        ci = find(strcmp(L.labels, chanList{kc}),1);
        if isempty(ci)
            pep = zeros(0,numel(win)); cep = zeros(0,numel(win),sum(thetaMask));
        else
            [pep, cep] = thetaEpochs(datICA(ci,:), fs, L.sacSamp, L.win, freqs, nCycles, baseMask, thetaMask);
        end
        POOL.ICA.powEp{kc}  = [POOL.ICA.powEp{kc};  pep];
        POOL.ICA.cplxEp{kc} = cat(1, POOL.ICA.cplxEp{kc}, cep);
    end
end
fprintf('PASS 2 done. Block-level ICA applied to all movies.\n');

%% Collapse pooled epochs -> power / ITPC timecourses ----------------------
% Power epochs were stored already averaged over theta freqs and z-scored per
% movie, so the pooled timecourse is just the mean over pooled trials.
% ITPC must be recomputed from pooled phase: |mean over pooled trials of e^{i*phase}|.
R = struct();
for m = 1:numel(methodNames)
    nm = methodNames{m};
    for kc = 1:numel(chanList)
        pw = POOL.(nm).powEp{kc};       % nPooledTrials x nTime (already normalized)
        cx = POOL.(nm).cplxEp{kc};      % nPooledTrials x nTime x nThetaFreqs (unit magnitude)
        if isempty(pw)
            R.(nm).pow{kc}=nan(1,numel(win)); R.(nm).itpc{kc}=nan(1,numel(win)); continue;
        end
        R.(nm).pow{kc}  = mean(pw, 1);
        % ITPC per theta frequency on pooled trials, then mean over freqs
        itpcPerF = squeeze(abs(mean(cx, 1)));      % nTime x nThetaFreqs
        R.(nm).itpc{kc} = mean(itpcPerF, 2)';      % 1 x nTime
    end
end

%% ---- Plot comparison: ONE FIGURE PER SHANK ------------------------------
methods = methodNames;   % for legend order
cols = struct('CMR',[0.2 0.5 0.2], 'WMREF',[0.2 0.4 0.8], 'ICA',[0.85 0.3 0.2], 'BIP',[0.5 0.2 0.6]);
chShank = strings(numel(chanList),1);
for i=1:numel(chanList)
    tok = regexp(chanList{i}, '^([A-Za-z]+''?)\d+', 'tokens','once');
    if ~isempty(tok), chShank(i)=tok{1}; end
end
shankList = unique(chShank(chShank~=""), 'stable');
poolTag = sprintf('b%d_pooled', block);

for s = 1:numel(shankList)
    ck = find(chShank == shankList{s});
    slug = regexprep(shankList{s}, '[^A-Za-z0-9]', 'p');
    nc = 2; nr = ceil(numel(ck)/nc);
    figH = max(200*nr, 400);

    % --- ITPC ---
    fh = figure('Color','w','Position',[40 40 700*nc figH],'Name',sprintf('%s ITPC pooled shank %s',subID,shankList{s}));
    tl = tiledlayout(nr,nc,'Padding','compact','TileSpacing','compact');
    for kk = 1:numel(ck)
        kc = ck(kk); ax = nexttile; hold(ax,'on');
        for m=1:numel(methods), nm=methods{m};
            plot(ax, tt, R.(nm).itpc{kc}, 'Color', cols.(nm), 'LineWidth',1.3); end
        xline(ax,0,':'); title(ax, chanList{kc},'Interpreter','none');
        if kk==1, legend(ax, methods,'Location','best','Box','off'); end
    end
    xlabel(tl,'time from saccade onset (s)'); ylabel(tl,'theta ITPC');
    title(tl, sprintf('%s %s (N=%d saccades) - theta ITPC, shank %s', subID, poolTag, nSacTotal, shankList{s}),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_itpc_shank_%s.png', subID, poolTag, slug)));

    % --- power ---
    fh = figure('Color','w','Position',[40 40 700*nc figH],'Name',sprintf('%s power pooled shank %s',subID,shankList{s}));
    tl = tiledlayout(nr,nc,'Padding','compact','TileSpacing','compact');
    for kk = 1:numel(ck)
        kc = ck(kk); ax = nexttile; hold(ax,'on');
        for m=1:numel(methods), nm=methods{m};
            plot(ax, tt, R.(nm).pow{kc}, 'Color', cols.(nm), 'LineWidth',1.3); end
        xline(ax,0,':'); yline(ax,0,':'); title(ax, chanList{kc},'Interpreter','none');
        if kk==1, legend(ax, methods,'Location','best','Box','off'); end
    end
    xlabel(tl,'time from saccade onset (s)'); ylabel(tl,'theta power (z vs baseline)');
    title(tl, sprintf('%s %s (N=%d saccades) - theta power, shank %s', subID, poolTag, nSacTotal, shankList{s}),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_power_shank_%s.png', subID, poolTag, slug)));

    % --- waveform (pooled broadband + theta-filtered, CMR) ---
    if showWaveform
        fh = figure('Color','w','Position',[40 40 700*nc figH],'Name',sprintf('%s waveform pooled shank %s',subID,shankList{s}));
        tl = tiledlayout(nr,nc,'Padding','compact','TileSpacing','compact');
        for kk = 1:numel(ck)
            kc = ck(kk); ax = nexttile;
            if isempty(POOL.bbEp{kc}), title(ax,[chanList{kc} ' (missing)']); continue; end
            yyaxis(ax,'left');  plot(ax, tt, mean(POOL.bbEp{kc},1), 'Color',[0.6 0.6 0.6],'LineWidth',1); ylabel(ax,'bb (\muV)');
            yyaxis(ax,'right'); plot(ax, tt, mean(POOL.thEp{kc},1), 'k','LineWidth',1.6); ylabel(ax,'\theta (\muV)');
            ax.YAxis(1).Color=[0.6 0.6 0.6]; ax.YAxis(2).Color='k';
            xline(ax,0,':'); title(ax, chanList{kc},'Interpreter','none');
        end
        xlabel(tl,'time from saccade onset (s)');
        title(tl, sprintf('%s %s (N=%d) - saccade-locked avg: broadband (grey) + theta-filt (black), shank %s. Count cycles at t=0.', ...
            subID, poolTag, nSacTotal, shankList{s}),'Interpreter','none');
        exportFig(fh, fullfile(outDir, sprintf('%s_%s_waveform_shank_%s.png', subID, poolTag, slug)));
    end
end

%% ---- Panel-I style: local vs common-mode (pooled) -----------------------
if plotLocalVsCommon
    postMask = tt >= localWin(1) & tt <= localWin(2);
    baselines = {'CMR','WMREF'};
    fh = figure('Color','w','Position',[80 80 520 260*numel(baselines)], ...
        'Name','local vs common-mode: bipolar minus reference (pooled)');
    tl = tiledlayout(numel(baselines),1,'Padding','compact','TileSpacing','compact');
    for bi = 1:numel(baselines)
        refName = baselines{bi};
        d = nan(numel(chanList),1);
        for kc = 1:numel(chanList)
            pb = R.BIP.pow{kc}; pr = R.(refName).pow{kc};
            if all(isnan(pb)) || all(isnan(pr)), continue; end
            d(kc) = mean(pb(postMask)) - mean(pr(postMask));
        end
        d = d(~isnan(d));
        nB = 5000; bm = zeros(nB,1);
        for b = 1:nB, bm(b) = mean(d(randi(numel(d), numel(d), 1))); end
        ci = prctile(bm, [2.5 97.5]); pTwo = 2*min(mean(bm<=0), mean(bm>=0));
        ax = nexttile; histogram(ax, bm, 40, 'FaceColor',[0.5 0.2 0.6],'EdgeColor','none'); hold(ax,'on');
        xline(ax, 0, 'k--', 'LineWidth',1.2);
        xline(ax, mean(bm), 'Color',[0.5 0.2 0.6],'LineWidth',1.5);
        sig = ''; if ci(1)>0 || ci(2)<0, sig = ' *'; end
        title(ax, sprintf('BIP - %s: mean %.2f, 95%% CI [%.2f %.2f], p=%.3f%s', ...
            refName, mean(bm), ci(1), ci(2), pTwo, sig), 'Interpreter','none');
        xlabel(ax,'\Delta theta power (bipolar - reference), z'); ylabel(ax,'bootstraps');
    end
    title(tl, sprintf('%s %s - local vs common-mode (post-saccade %.0f-%.0f ms, %d contacts, N=%d saccades)', ...
        subID, poolTag, localWin(1)*1000, localWin(2)*1000, numel(chanList), nSacTotal),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_local_vs_common.png', subID, poolTag)));
    fprintf('  local-vs-common-mode (pooled): BIP<ref (negative) = common-mode; straddles 0 = local.\n');
end

save(fullfile(outDir, sprintf('%s_%s_ica_compare.mat', subID, poolTag)), ...
    'R','chanList','tt','thetaBand','moviesToPool','perMovieN','nSacTotal','icaInfo');
fprintf('Done. Pooled comparison figures in %s\n', outDir);

%% ======================= local functions ================================
function L = loadMovieData(subID, block, movieNum, taskDir, timesDir, fixDir, ...
        shanks, wmRef, applyNotch, thetaBand, freqs, thetaMask, nCycles, ...
        epochWin, baselineWin, isiGate)
% PASS 1 for one movie: load EDF, apply CMR/WMREF/BIP, epoch+normalize those
% within-movie, and STASH the referenced continuous data + saccade samples so a
% single block-level ICA can be fit later. Returns [] if the movie can't load.
% (ICA epochs are filled in pass 2 after the block ICA is fit.)
L = [];
[startSec, endSec] = loadMovieWindow(timesDir, subID, block, movieNum);
edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block%d.EDF', subID, block));
if exist(edfPath,'file')~=2
    hits = dir(fullfile(taskDir,'**','*.EDF')); if isempty(hits), return; end
    edfPath = fullfile(hits(1).folder, hits(1).name);
end
D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
fs = D.fs;

% saccades -> samples
fixStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
fpath = fullfile(fixDir, [fixStem '_fix.mat']);
if exist(fpath,'file')~=2, warning('no _fix.mat for movie %d', movieNum); return; end
Sfx = load(fpath);
[sacTable, tobiiOnsetUs] = getSaccades(Sfx);
edfSec  = tobiiToEDF(sacTable.start_tobii_us, startSec, tobiiOnsetUs, fs);
sacSamp = round((edfSec - D.t(1))*fs) + 1;
isi = [inf; diff(sort(edfSec))]; sacSamp = sacSamp(isi >= isiGate);
win = round(epochWin(1)*fs):round(epochWin(2)*fs);
edgeOK = sacSamp+win(1)>=1 & sacSamp+win(end)<=size(D.data,2);
sacSamp = sacSamp(edgeOK);
if numel(sacSamp) < 5, warning('movie %d: only %d saccades, skipping', movieNum, numel(sacSamp)); return; end

% references (deterministic, per movie)
[datCMR, labCMR] = ieeg_reref(D.data, D.labels, 'median');
[datWM,  labWM ] = ieeg_reref(D.data, D.labels, 'wmref', wmRef);
[datBIP, labBIP] = ieeg_reref(D.data, D.labels, 'bipolar');

tt = win/fs; baseMask = tt>=baselineWin(1) & tt<=baselineWin(2);
chanList = expandShanks(labCMR, shanks);

L = struct(); L.fs=fs; L.win=win; L.tt=tt; L.chanList=chanList; L.nSac=numel(sacSamp);
L.movieNum = movieNum;
% stash what block ICA needs: the referenced continuous data (CMR domain, same
% as the single-movie ICA input was) + labels + saccade samples for this movie
L.rawData = datCMR;         % ICA is fit on the common-referenced signal
L.labels  = labCMR;
L.sacSamp = sacSamp;

% epoch the non-ICA methods now
mm = {'CMR',datCMR,labCMR; 'WMREF',datWM,labWM; 'BIP',datBIP,labBIP};
for m = 1:size(mm,1)
    nm = mm{m,1}; dat = mm{m,2}; lab = mm{m,3};
    L.(nm).powEp   = cell(1,numel(chanList));
    L.(nm).cplxEp  = cell(1,numel(chanList));
    for kc = 1:numel(chanList)
        if strcmp(nm,'BIP'), ci = find(startsWith(lab, [chanList{kc} '-']),1);
        else,                ci = find(strcmp(lab, chanList{kc}),1); end
        if isempty(ci)
            L.(nm).powEp{kc}=zeros(0,numel(win)); L.(nm).cplxEp{kc}=zeros(0,numel(win),sum(thetaMask)); continue;
        end
        [pep, cep] = thetaEpochs(dat(ci,:), fs, sacSamp, win, freqs, nCycles, baseMask, thetaMask);
        L.(nm).powEp{kc}  = pep;
        L.(nm).cplxEp{kc} = cep;
    end
end

% waveform epochs from CMR: broadband + theta-filtered (per movie)
[zt,pt,kt] = butter(4, thetaBand/(fs/2), 'bandpass'); [sosT,gT] = zp2sos(zt,pt,kt);
L.bbEp = cell(1,numel(chanList)); L.thEp = cell(1,numel(chanList));
for kc = 1:numel(chanList)
    ci = find(strcmp(labCMR, chanList{kc}),1);
    if isempty(ci), L.bbEp{kc}=zeros(0,numel(win)); L.thEp{kc}=zeros(0,numel(win)); continue; end
    sig = datCMR(ci,:); thf = filtfilt(sosT,gT,sig);
    bb = zeros(numel(sacSamp),numel(win)); th = zeros(numel(sacSamp),numel(win));
    for j=1:numel(sacSamp), bb(j,:)=sig(sacSamp(j)+win); th(j,:)=thf(sacSamp(j)+win); end
    L.bbEp{kc}=bb; L.thEp{kc}=th;
end
end

function [powEp, cplxEp] = thetaEpochs(sig, fs, sacSamp, win, freqs, nCyc, baseMask, thetaMask)
% Per-trial theta power epochs (z vs this-movie baseline, averaged over theta
% freqs) and per-trial per-frequency COMPLEX analytic epochs (for ITPC). Pooling
% concatenates both across movies along the trial dimension; ITPC is then
% computed per frequency on pooled trials and averaged over theta freqs, exactly
% matching the single-movie script's ITPC definition.
nT = numel(win); nTr = numel(sacSamp); tf = find(thetaMask); nTf = numel(tf);
powAccum = zeros(nTr, nT);            % sum of z-scored power across theta freqs
cplxEp   = zeros(nTr, nT, nTf);       % per-freq unit-magnitude analytic (phase carrier)
for kk = 1:nTf
    f = freqs(tf(kk));
    an = morletConv(sig, fs, f, nCyc);
    ep = zeros(nTr, nT);
    for j=1:nTr, ep(j,:) = an(sacSamp(j)+win); end
    pw = abs(ep).^2;
    b = mean(pw(:,baseMask),2); s = std(pw(:,baseMask),0,2); s(s==0)=1;
    powAccum = powAccum + (pw - b)./s;
    cplxEp(:,:,kk) = ep ./ max(abs(ep), eps);   % unit magnitude: keeps phase only
end
powEp = powAccum / nTf;               % mean z-power over theta band, per trial
end

function [unmix, bad, icaInfo] = fitBlockICA(MV, fs, win, method, numComp, ...
        thresh, forced, maxAuto, thetaBand, outDir, subID, block)
% Fit ONE ICA across ALL movies in the block. Each movie is a SEPARATE TRIAL in
% the FieldTrip struct -- ft_componentanalysis uses all movies' samples for the
% decomposition but never concatenates them end-to-end (no join transients).
% Saccade components are scored by POOLING every movie's saccade-locked epochs,
% then flagged once and removed from every movie in pass 2.
assert(exist('ft_componentanalysis','file')==2, 'FieldTrip not on path.');
labels = MV{1}.labels;

% multi-trial raw: one trial per movie
raw = struct(); raw.label = labels(:); raw.fsample = fs;
raw.trial = cell(1,numel(MV)); raw.time = cell(1,numel(MV));
for mi = 1:numel(MV)
    raw.trial{mi} = MV{mi}.rawData;
    raw.time{mi}  = (0:size(MV{mi}.rawData,2)-1)/fs;
end
cfg = struct(); cfg.method = method; if ~isempty(numComp), cfg.numcomponent = numComp; end
cfg.demean = 'yes';
comp = ft_componentanalysis(cfg, raw);
icaLabels = comp.label;   % component labels
nSacAll = sum(cellfun(@(L) numel(L.sacSamp), MV));

% score each component: pool saccade-locked averages across all movies
tw = win/fs; baseM = tw < -0.05; peakM = tw>=-0.02 & tw<=0.05;
nC = numel(icaLabels); score=zeros(nC,1); thetaFrac=zeros(nC,1);
for c = 1:nC
    allEp = [];
    for mi = 1:numel(MV)
        Cc = comp.trial{mi}(c,:);          % this component's timecourse in movie mi
        ss = MV{mi}.sacSamp;
        ep = arrayfun(@(s) Cc(s+win), ss, 'uni',0);
        allEp = [allEp; cat(1, ep{:})]; %#ok<AGROW>
    end
    sla = mean(allEp,1); sla = sla - mean(sla(baseM));
    score(c) = max(abs(sla(peakM))) / max(std(sla(baseM)), eps);
    % theta fraction from concatenated component (spectrum only; safe to concat here)
    allC = cell2mat(cellfun(@(t) t(c,:), comp.trial, 'uni',0));
    thetaFrac(c) = bandFraction(allC, fs, thetaBand, [2 40]);
end

if ~isempty(forced), bad = forced(:)';
else
    [~,ord]=sort(score,'descend'); bad=ord(score(ord)>thresh)';
    if numel(bad)>maxAuto, bad=bad(1:maxAuto); end
end
fprintf('  BLOCK ICA (%d movies, %d saccades, %d comps): flagged %s\n', ...
    numel(MV), nSacAll, nC, mat2str(bad));
if isempty(bad)
    [ss2,so]=sort(score,'descend');
    warning('Block ICA flagged NO saccade comp (top %.1f < %.1f); ICA line = uncleaned copy.', ss2(1), thresh);
end
for b=bad
    fprintf('     comp %d: score=%.1f, theta-frac=%.3f%s\n', b, score(b), thetaFrac(b), ...
        ternary(thetaFrac(b)>0.25,'  <-- contains substantial theta',''));
end

% diagnostic figure (pooled saccade-locked averages)
diagComps = unique([bad, reshape(topN(score,4),1,[])],'stable');
fh = figure('Color','w','Position',[60 60 900 240*numel(diagComps)],'Name','block ICA diagnostic');
tl = tiledlayout(numel(diagComps),2,'Padding','compact','TileSpacing','compact');
for k=1:numel(diagComps)
    c=diagComps(k); allEp=[]; allC=cell2mat(cellfun(@(t) t(c,:), comp.trial,'uni',0));
    for mi=1:numel(MV)
        Cc = comp.trial{mi}(c,:); ss=MV{mi}.sacSamp;
        ep=arrayfun(@(s) Cc(s+win), ss,'uni',0); allEp=[allEp; cat(1,ep{:})]; %#ok<AGROW>
    end
    sla=mean(allEp,1); sla=sla-mean(sla(baseM));
    ax=nexttile; plot(ax,tw,sla,'k','LineWidth',1.3); xline(ax,0,':');
    title(ax,sprintf('comp %d saccade-avg (score %.1f)%s',c,score(c),ternary(ismember(c,bad),' [REMOVED]','')),'Interpreter','none');
    xlabel(ax,'s from saccade');
    ax2=nexttile; [P,F]=pwelch(allC,2048,[],[],fs);
    plot(ax2,F,10*log10(P),'k'); xlim(ax2,[0 40]); hold(ax2,'on');
    yl=ylim(ax2); patch(ax2,[thetaBand(1) thetaBand(2) thetaBand(2) thetaBand(1)],[yl(1) yl(1) yl(2) yl(2)],[1 .8 .2],'FaceAlpha',0.25,'EdgeColor','none');
    title(ax2,sprintf('comp %d spectrum (theta frac %.3f)',c,thetaFrac(c))); xlabel(ax2,'Hz');
end
title(tl, sprintf('%s b%d BLOCK ICA: pooled saccade-avg (left) + spectrum (right)', subID, block));
exportFig(fh, fullfile(outDir, sprintf('%s_b%d_pooled_ica_components.png',subID,block)));

% keep the mixing/unmixing so applyICA can reconstruct each movie
icaInfo = struct('removed',bad,'score',score,'thetaFrac',thetaFrac,'method',method, ...
    'nComp',nC,'nSac',nSacAll);
unmix = struct('unmixing',comp.unmixing,'topo',comp.topo,'label',{comp.label},'topolabel',{comp.topolabel});
end

function dat = applyICA(rawData, unmix, bad)
% Reconstruct one movie's channels after removing the block-ICA 'bad' components.
% Matches ft_rejectcomponent: SUBTRACT only the bad components from the ORIGINAL
% data, so the out-of-subspace variance (dropped by PCA reduction) is preserved
% and channels are unchanged when nothing is removed.
%   data_clean = data - topo(:,bad) * (unmixing(bad,:) * data)
if isempty(bad), dat = rawData; return; end
comps_bad = unmix.unmixing(bad, :) * rawData;     % nBad x time
dat = rawData - unmix.topo(:, bad) * comps_bad;   % channel space, only bad removed
end

function movies = discoverMovies(timesDir, subID, block)
% Find movie numbers present for this block. loadMovieWindow returns an 'info'
% struct whose .all field lists every movie in the block; read it directly.
% Fall back to probing 1..12 if .all is unavailable.
movies = [];
try
    [~,~,info] = loadMovieWindow(timesDir, subID, block, 1);
    if isfield(info,'all') && ismember('movie_idx', info.all.Properties.VariableNames)
        movies = sort(double(unique(info.all.movie_idx(:)))');
        return;
    end
catch
    % movie 1 may not exist; fall through to probe
end
for mv = 1:12
    try
        [s,e] = loadMovieWindow(timesDir, subID, block, mv);
        if ~isempty(s) && ~isempty(e) && e>s, movies(end+1)=mv; end %#ok<AGROW>
    catch
    end
end
end

function frac = bandFraction(x, fs, band, ref)
[P,F] = pwelch(x, 2048, [], [], fs);
frac = sum(P(F>=band(1)&F<=band(2))) / max(sum(P(F>=ref(1)&F<=ref(2))), eps);
end

function idx = topN(v, n), [~,o]=sort(v,'descend'); idx=o(1:min(n,numel(o))); end

function an = morletConv(sig, fs, f, nCyc)
sigma = nCyc/(2*pi*f); tw = -3*sigma:1/fs:3*sigma;
w = exp(2i*pi*f*tw).*exp(-tw.^2/(2*sigma^2)); w = w/sqrt(sum(abs(w).^2));
L = numel(w); h = floor(L/2);
full = conv(sig, w, 'full'); an = full(h+1 : h+numel(sig));
end

function [sacTable, tobiiOnsetUs] = getSaccades(Sfx)
if isfield(Sfx,'events')
    ev = Sfx.events; ty = string(ev.type);
    sacTable = ev(ty=="saccade", :);
    if ~ismember('start_tobii_us', sacTable.Properties.VariableNames)
        error('events has no start_tobii_us'); end
else
    error('no events table in _fix.mat');
end
if isfield(Sfx,'tobii_ts'), tobiiOnsetUs = Sfx.tobii_ts(1);
else, tobiiOnsetUs = min(sacTable.start_tobii_us); end
end

function chans = expandShanks(labels, shanks)
want=upper(string(shanks(:)')); sh=strings(numel(labels),1); num=nan(numel(labels),1);
for i=1:numel(labels)
    tok=regexp(labels{i},'^([A-Za-z]+''?)(\d+)','tokens','once');
    if ~isempty(tok), sh(i)=tok{1}; num(i)=str2double(tok{2}); end
end
base=erase(sh,"'"); keep=ismember(upper(base),want)&sh~=""; idx=find(keep);
T=table(sh(idx),num(idx),labels(idx),'VariableNames',{'sh','n','lab'}); T=sortrows(T,{'sh','n'});
chans=reshape(cellstr(T.lab),1,[]);
end

function out=ternary(c,a,b), if c, out=a; else, out=b; end, end

function exportFig(fh,png)
try, exportgraphics(fh,png,'Resolution',150); catch, print(fh,png,'-dpng'); end
end
