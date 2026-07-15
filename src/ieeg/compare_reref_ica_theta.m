%% Compare saccade-artifact handling: CMR vs white-matter ref vs ICA
%
%  Runs the saccade-locked THETA analysis (power + ITPC) three ways on the same
%  movie, so you can judge whether a theta effect survives each artifact-removal
%  method -- and specifically whether white-matter referencing is removing real
%  theta (your concern). The three cleanings:
%    1) CMR   : common median reference
%    2) WMREF : per-shank white-matter reference (your wmRef map)
%    3) ICA   : FieldTrip ft_componentanalysis on ALL contacts; the saccade
%               component(s) are auto-flagged, shown for inspection, and removed;
%               channels are reconstructed without them.
%
%  If theta holds up under ICA (which removes the artifact WITHOUT subtracting
%  one contact from another) but collapses under WMREF, WMREF was over-
%  subtracting. If it holds under all three, the theta is robust.
%
%  A diagnostic figure shows each removed ICA component's saccade-locked average
%  and spectrum, so you can SEE whether it contains theta before trusting the
%  removal.
%
%  Requires: FieldTrip on path (ft_componentanalysis, ft_rejectcomponent),
%  BioSig (sload). Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF.
% -------------------------------------------------------------------------
clear; clc; close all;
rng(1);

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
movieNum    = 1;
shanks      = {'A','B','D','E','F'};         % shanks to SHOW in the theta comparison
% Per-shank white-matter contacts for the WMREF condition. MUST be filled with
% this subject's ACTUAL WM contacts, in the exact label format, for every shank
% in 'shanks' above -- otherwise that shank falls back to unreferenced and the
% WMREF line is invalid. Primed shanks in double quotes.
wmRef  = {'A','A9'; "A'","A'5"; 'B','B8'; "B'","B'7"; 'D','D6'; 'E','E6'; "E'","E'2"; 'F','F3'};   % <-- REPLACE with real WM contacts
applyNotch  = true;

% theta / wavelet
thetaBand   = [4 8];
freqRange   = [2 30];
nFreq       = 40;
nCycles     = 7;
epochWin    = [-0.5 0.5];
baselineWin = [-0.4 -0.1];
isiGate     = 0.3;                 % s; drop saccades preceded by <isiGate (prev)

% ICA
icaMethod       = 'fastica';       % 'fastica' | 'runica'
icaNumComponent = 40;              % PCA-reduce to this many comps before ICA.
                                   % Strongly recommended: full-rank (251) ICA is slow
                                   % (~400 s) and near-singular after CMR (RCOND warnings).
                                   % 30-50 captures the high-variance saccade artifact.
sacCompThresh   = 5;               % auto-flag components with saccade-lockedness score > this
componentsToRemove = [];           % [] = use auto-flagged; or set explicit indices after inspecting
maxAutoRemove   = 3;               % cap on how many components auto-removal will take

% Saccade-locked WAVEFORM diagnostic (to judge oscillation vs transient by eye):
% plots the saccade-locked average of the broadband signal and the theta-filtered
% signal per channel, so you can see whether theta-band activity at t=0 is a single
% deflection (artifact) or several sustained cycles (real oscillation).
showWaveform = true;
plotLocalVsCommon = true;      % panel-I-style bootstrap: is post-saccade theta local or common-mode?
localWin        = [0.05 0.45]; % post-saccade window (s) for the local-vs-common power comparison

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

%% Load movie window + EDF --------------------------------------------------
[startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum);
fprintf('%s b%d m%d: [%.1f %.1f] s\n', subID, block, movieNum, startSec, endSec);
edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block%d.EDF', subID, block));
if exist(edfPath,'file')~=2
    hits = dir(fullfile(taskDir,'**','*.EDF')); assert(~isempty(hits),'no EDF'); 
    edfPath = fullfile(hits(1).folder, hits(1).name);
end
D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
fs = D.fs;

%% Saccades -> sample indices ----------------------------------------------
fixStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
Sfx = load(fullfile(fixDir, [fixStem '_fix.mat']));
[sacTable, tobiiOnsetUs] = getSaccades(Sfx);           % start_tobii_us + anchor
edfSec = tobiiToEDF(sacTable.start_tobii_us, startSec, tobiiOnsetUs, fs);
sacSamp = round((edfSec - D.t(1))*fs) + 1;
% ISI gate (previous)
isi = [inf; diff(sort(edfSec))];
sacSamp = sacSamp(isi >= isiGate);
win  = round(epochWin(1)*fs):round(epochWin(2)*fs);
edgeOK = sacSamp+win(1)>=1 & sacSamp+win(end)<=size(D.data,2);
sacSamp = sacSamp(edgeOK);
fprintf('saccades used: %d\n', numel(sacSamp));

%% ---- Method 1: CMR -------------------------------------------------------
[datCMR, labCMR] = ieeg_reref(D.data, D.labels, 'median');

%% ---- Method 2: white-matter reference -----------------------------------
[datWM, labWM] = ieeg_reref(D.data, D.labels, 'wmref', wmRef);
% guard: warn if any shank we intend to SHOW (incl. primes) has no WM contact
wmShanksHave = upper(erase(string(wmRef(:,1)), "'"));   % base letters present in map
shownChans = expandShanks(D.labels, shanks);
shownShanks = unique(regexprep(shownChans, '\d+$', ''));  % e.g. B, B', C', ...
for kk = 1:numel(shownShanks)
    if ~any(strcmp(string(wmRef(:,1)), shownShanks{kk}))
        warning('Shown shank %s has no WM contact in wmRef -- its WMREF line will be unreferenced/invalid.', shownShanks{kk});
    end
end

%% ---- Method 3: ICA (all contacts) ---------------------------------------
[datICA, labICA, icaInfo] = icaClean(D.data, D.labels, fs, sacSamp, win, ...
    icaMethod, icaNumComponent, sacCompThresh, componentsToRemove, maxAutoRemove, ...
    thetaBand, baselineWin, epochWin, outDir, subID, block, movieNum);

%% ---- Method 4: bipolar (adjacent-difference) ----------------------------
% Diagnostic for local vs common-mode: bipolar cancels signal shared across
% adjacent contacts (common-mode) and keeps signal with a spatial gradient
% (local). Labels become pairs, e.g. "A5-A6". NOT the analysis reference --
% it under-estimates partially-shared local theta -- but it is the clean test
% for whether the saccade-locked theta is local or common-mode.
[datBIP, labBIP] = ieeg_reref(D.data, D.labels, 'bipolar');

%% ---- Theta three ways, on the shanks to show ----------------------------
freqs = logspace(log10(freqRange(1)), log10(freqRange(2)), nFreq);
tt = win/fs; baseMask = tt>=baselineWin(1) & tt<=baselineWin(2);
thetaMask = freqs>=thetaBand(1) & freqs<=thetaBand(2);

methods = {'CMR', datCMR, labCMR; 'WMREF', datWM, labWM; 'ICA', datICA, labICA; 'BIP', datBIP, labBIP};
chanList = expandShanks(labCMR, shanks);           % same channel names across methods
fprintf('showing %d channels: %s\n', numel(chanList), strjoin(chanList, ', '));

R = struct();
for m = 1:size(methods,1)
    name = methods{m,1}; dat = methods{m,2}; lab = methods{m,3};
    for kc = 1:numel(chanList)
        if strcmp(name,'BIP')
            % bipolar labels are pairs "A5-A6"; match the pair STARTING at this contact
            ci = find(startsWith(lab, [chanList{kc} '-']), 1);
        else
            ci = find(strcmp(lab, chanList{kc}), 1);
        end
        if isempty(ci), R.(name).pow{kc}=nan(1,numel(win)); R.(name).itpc{kc}=nan(1,numel(win)); continue; end
        [tp, ti] = thetaTimecourse(dat(ci,:), fs, sacSamp, win, freqs, nCycles, baseMask, thetaMask);
        R.(name).pow{kc} = tp; R.(name).itpc{kc} = ti;
    end
end

%% ---- Plot comparison: ONE FIGURE PER SHANK ------------------------------
cols = struct('CMR',[0.2 0.5 0.2], 'WMREF',[0.2 0.4 0.8], 'ICA',[0.85 0.3 0.2], 'BIP',[0.5 0.2 0.6]);
% group the shown channels by shank
chShank = strings(numel(chanList),1);
for i=1:numel(chanList)
    tok = regexp(chanList{i}, '^([A-Za-z]+''?)\d+', 'tokens','once');
    if ~isempty(tok), chShank(i)=tok{1}; end
end
shankList = unique(chShank(chShank~=""), 'stable');

% theta-filter (stable SOS) for the waveform view
[zt, pt, kt] = butter(4, thetaBand/(fs/2), 'bandpass'); [sosT, gT] = zp2sos(zt, pt, kt);

for s = 1:numel(shankList)
    ck = find(chShank == shankList{s});          % channel indices on this shank
    slug = regexprep(shankList{s}, '[^A-Za-z0-9]', 'p');   % A' -> Ap for filenames
    nc = 2; nr = ceil(numel(ck)/nc);
    figH = max(200*nr, 400);

    % --- ITPC ---
    fh = figure('Color','w','Position',[40 40 700*nc figH],'Name',sprintf('%s ITPC shank %s',subID,shankList{s}));
    tl = tiledlayout(nr,nc,'Padding','compact','TileSpacing','compact');
    for kk = 1:numel(ck)
        kc = ck(kk); ax = nexttile; hold(ax,'on');
        for m=1:size(methods,1), name=methods{m,1};
            plot(ax, tt, R.(name).itpc{kc}, 'Color', cols.(name), 'LineWidth',1.3); end
        xline(ax,0,':'); title(ax, chanList{kc},'Interpreter','none');
        if kk==1, legend(ax, methods(:,1),'Location','best','Box','off'); end
    end
    xlabel(tl,'time from saccade onset (s)'); ylabel(tl,'theta ITPC');
    title(tl, sprintf('%s b%d m%d - theta ITPC, shank %s', subID, block, movieNum, shankList{s}),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_b%d_m%d_itpc_shank_%s.png', subID, block, movieNum, slug)));

    % --- power ---
    fh = figure('Color','w','Position',[40 40 700*nc figH],'Name',sprintf('%s power shank %s',subID,shankList{s}));
    tl = tiledlayout(nr,nc,'Padding','compact','TileSpacing','compact');
    for kk = 1:numel(ck)
        kc = ck(kk); ax = nexttile; hold(ax,'on');
        for m=1:size(methods,1), name=methods{m,1};
            plot(ax, tt, R.(name).pow{kc}, 'Color', cols.(name), 'LineWidth',1.3); end
        xline(ax,0,':'); yline(ax,0,':'); title(ax, chanList{kc},'Interpreter','none');
        if kk==1, legend(ax, methods(:,1),'Location','best','Box','off'); end
    end
    xlabel(tl,'time from saccade onset (s)'); ylabel(tl,'theta power (z vs baseline)');
    title(tl, sprintf('%s b%d m%d - theta power, shank %s', subID, block, movieNum, shankList{s}),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_b%d_m%d_power_shank_%s.png', subID, block, movieNum, slug)));

    % --- waveform (broadband + theta-filtered) ---
    if showWaveform
        fh = figure('Color','w','Position',[40 40 700*nc figH],'Name',sprintf('%s waveform shank %s',subID,shankList{s}));
        tl = tiledlayout(nr,nc,'Padding','compact','TileSpacing','compact');
        for kk = 1:numel(ck)
            kc = ck(kk); ci = find(strcmp(labCMR, chanList{kc}), 1);
            ax = nexttile;
            if isempty(ci), title(ax,[chanList{kc} ' (missing)']); continue; end
            sig = datCMR(ci,:); thetaFilt = filtfilt(sosT, gT, sig);
            bb = zeros(numel(sacSamp), numel(win)); th = zeros(numel(sacSamp), numel(win));
            for j=1:numel(sacSamp), bb(j,:)=sig(sacSamp(j)+win); th(j,:)=thetaFilt(sacSamp(j)+win); end
            yyaxis(ax,'left');  plot(ax, tt, mean(bb,1), 'Color',[0.6 0.6 0.6],'LineWidth',1); ylabel(ax,'bb (\muV)');
            yyaxis(ax,'right'); plot(ax, tt, mean(th,1), 'k','LineWidth',1.6); ylabel(ax,'\theta (\muV)');
            ax.YAxis(1).Color=[0.6 0.6 0.6]; ax.YAxis(2).Color='k';
            xline(ax,0,':'); title(ax, chanList{kc},'Interpreter','none');
        end
        xlabel(tl,'time from saccade onset (s)');
        title(tl, sprintf('%s b%d m%d - saccade-locked avg: broadband (grey) + theta-filt (black), shank %s. Count cycles at t=0.', ...
            subID, block, movieNum, shankList{s}),'Interpreter','none');
        exportFig(fh, fullfile(outDir, sprintf('%s_b%d_m%d_waveform_shank_%s.png', subID, block, movieNum, slug)));
    end
end

%% ---- Panel-I style: is the post-saccade theta local or common-mode? -----
% Mirrors the supplementary figure: bootstrap the per-contact difference in
% post-saccade theta power between BIPOLAR and a monopolar-family reference.
% If bipolar power is significantly BELOW the reference (difference < 0), the
% theta was largely shared across adjacent contacts = COMMON-MODE (cancelled
% by bipolar). If the difference straddles zero (n.s.), the theta survives
% bipolar = LOCAL. Computed over ALL shown contacts, in the post-saccade
% window, for CMR and WMREF as the baselines.
if plotLocalVsCommon
    postMask = tt >= localWin(1) & tt <= localWin(2);
    baselines = {'CMR','WMREF'};
    fh = figure('Color','w','Position',[80 80 520 260*numel(baselines)], ...
        'Name','local vs common-mode: bipolar minus reference');
    tl = tiledlayout(numel(baselines),1,'Padding','compact','TileSpacing','compact');
    for bi = 1:numel(baselines)
        refName = baselines{bi};
        d = nan(numel(chanList),1);
        for kc = 1:numel(chanList)
            pb = R.BIP.pow{kc}; pr = R.(refName).pow{kc};
            if all(isnan(pb)) || all(isnan(pr)), continue; end
            d(kc) = mean(pb(postMask)) - mean(pr(postMask));   % bipolar - reference
        end
        d = d(~isnan(d));
        % bootstrap the mean of the per-contact difference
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
    title(tl, sprintf('%s b%d m%d - local vs common-mode (post-saccade %.0f-%.0f ms, N=%d contacts)', ...
        subID, block, movieNum, localWin(1)*1000, localWin(2)*1000, numel(chanList)),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_b%d_m%d_local_vs_common.png', subID, block, movieNum)));
    fprintf('  local-vs-common-mode: BIP<ref (negative) = common-mode; straddles 0 = local.\n');
end

save(fullfile(outDir, sprintf('%s_b%d_m%d_ica_compare.mat', subID, block, movieNum)), ...
    'R','chanList','tt','icaInfo','thetaBand');
fprintf('Done. Comparison figures + ICA diagnostic in %s\n', outDir);

%% ======================= local functions ================================
function [datC, labC, icaInfo] = icaClean(data, labels, fs, sacSamp, win, method, ...
        numComp, thresh, forced, maxAuto, thetaBand, baselineWin, epochWin, outDir, subID, block, movieNum)
% Run ICA on all iEEG contacts, flag saccade component(s), remove, reconstruct.
assert(exist('ft_componentanalysis','file')==2, 'FieldTrip not on path (ft_componentanalysis).');

% build FieldTrip raw struct (one continuous trial)
raw = struct();
raw.trial  = {data};
raw.time   = {(0:size(data,2)-1)/fs};
raw.label  = labels(:);
raw.fsample= fs;

cfg = struct(); cfg.method = method; if ~isempty(numComp), cfg.numcomponent = numComp; end
cfg.demean = 'yes';
comp = ft_componentanalysis(cfg, raw);
C = comp.trial{1};                        % nComp x time

% saccade-lockedness score per component + theta content
tw = win/fs; baseM = tw < -0.05; peakM = tw>=-0.02 & tw<=0.05;
nC = size(C,1); score = zeros(nC,1); thetaFrac = zeros(nC,1);
for c = 1:nC
    ep = arrayfun(@(s) C(c, s+win), sacSamp, 'uni', 0); ep = cat(1, ep{:});
    sla = mean(ep,1); sla = sla - mean(sla(baseM));
    score(c) = max(abs(sla(peakM))) / max(std(sla(baseM)), eps);
    thetaFrac(c) = bandFraction(C(c,:), fs, thetaBand, [2 40]);
end

% choose components to remove
if ~isempty(forced)
    bad = forced(:)';
else
    [~, ord] = sort(score, 'descend');
    bad = ord(score(ord) > thresh)'; 
    if numel(bad) > maxAuto, bad = bad(1:maxAuto); end
end
fprintf('  ICA: %d components; flagged saccade component(s): %s\n', nC, mat2str(bad));
if isempty(bad)
    [ss, so] = sort(score, 'descend');
    warning(['ICA flagged NO saccade component (top score %.1f < threshold %.1f). ' ...
        'The ICA-cleaned condition will be IDENTICAL to its input (no cleaning). ' ...
        'This usually means no isolable saccade artifact exists in this data. ' ...
        'Top components: %s (scores %s).'], ss(1), thresh, ...
        mat2str(so(1:min(4,nC))'), mat2str(round(ss(1:min(4,nC))',1)));
    fprintf('  >> ICA did nothing; treat the ICA line as a copy of the input, not a cleaned result.\n');
end
for b = bad
    fprintf('     comp %d: saccade-score=%.1f, theta-fraction=%.3f%s\n', b, score(b), thetaFrac(b), ...
        ternary(thetaFrac(b)>0.25, '  <-- WARNING: contains substantial theta', ''));
end

% diagnostic figure: each flagged component's saccade-locked average + spectrum
diagComps = unique([bad, reshape(topN(score,4),1,[])], 'stable');
fh = figure('Color','w','Position',[60 60 900 240*numel(diagComps)], 'Name','ICA saccade-component diagnostic');
tl = tiledlayout(numel(diagComps), 2, 'Padding','compact','TileSpacing','compact');
for k = 1:numel(diagComps)
    c = diagComps(k);
    ep = arrayfun(@(s) C(c, s+win), sacSamp, 'uni', 0); ep = cat(1, ep{:});
    sla = mean(ep,1); sla = sla - mean(sla(baseM));
    ax = nexttile; plot(ax, tw, sla, 'k','LineWidth',1.3); xline(ax,0,':');
    title(ax, sprintf('comp %d - saccade-locked avg (score %.1f)%s', c, score(c), ...
        ternary(ismember(c,bad),' [REMOVED]','')),'Interpreter','none');
    xlabel(ax,'s from saccade'); 
    ax2 = nexttile; [P,F] = pwelch(C(c,:), 2048, [], [], fs);
    plot(ax2, F, 10*log10(P),'k'); xlim(ax2,[0 40]); hold(ax2,'on');
    yl=ylim(ax2); patch(ax2,[thetaBand(1) thetaBand(2) thetaBand(2) thetaBand(1)], ...
        [yl(1) yl(1) yl(2) yl(2)], [1 .8 .2], 'FaceAlpha',0.25,'EdgeColor','none');
    title(ax2, sprintf('comp %d spectrum (theta frac %.3f)', c, thetaFrac(c))); xlabel(ax2,'Hz');
end
title(tl, 'ICA components: saccade-locked average (left) + spectrum (right); theta band shaded');
try, exportgraphics(fh, fullfile(outDir, sprintf('%s_b%d_m%d_ica_components.png',subID,block,movieNum)),'Resolution',150);
catch, print(fh, fullfile(outDir, sprintf('%s_b%d_m%d_ica_components.png',subID,block,movieNum)),'-dpng'); end

% remove and reconstruct
cfgr = struct(); cfgr.component = bad; cfgr.demean = 'no';
clean = ft_rejectcomponent(cfgr, comp, raw);
datC = clean.trial{1}; labC = labels;
icaInfo = struct('removed',bad,'score',score,'thetaFrac',thetaFrac,'method',method);
end

function frac = bandFraction(x, fs, band, ref)
[P,F] = pwelch(x, 2048, [], [], fs);
frac = sum(P(F>=band(1)&F<=band(2))) / max(sum(P(F>=ref(1)&F<=ref(2))), eps);
end

function idx = topN(v, n), [~,o]=sort(v,'descend'); idx=o(1:min(n,numel(o))); end

function [tp, ti] = thetaTimecourse(sig, fs, sacSamp, win, freqs, nCyc, baseMask, thetaMask)
% theta-band-averaged power (z vs baseline) and ITPC timecourse, locked to saccade
nT = numel(win); nTr = numel(sacSamp);
POW = zeros(sum(thetaMask), nT); ITP = zeros(sum(thetaMask), nT);
tf = find(thetaMask); 
for kk = 1:numel(tf)
    f = freqs(tf(kk));
    an = morletConv(sig, fs, f, nCyc);
    ep = zeros(nTr, nT);
    for j=1:nTr, ep(j,:) = an(sacSamp(j)+win); end
    pw = abs(ep).^2;
    b = mean(pw(:,baseMask),2); s = std(pw(:,baseMask),0,2); s(s==0)=1;
    POW(kk,:) = mean((pw - b)./s, 1);
    ITP(kk,:) = abs(mean(exp(1i*angle(ep)),1));
end
tp = mean(POW,1); ti = mean(ITP,1);
end

function an = morletConv(sig, fs, f, nCyc)
sigma = nCyc/(2*pi*f); tw = -3*sigma:1/fs:3*sigma;
w = exp(2i*pi*f*tw).*exp(-tw.^2/(2*sigma^2)); w = w/sqrt(sum(abs(w).^2));
L = numel(w); h = floor(L/2);
full = conv(sig, w, 'full'); an = full(h+1 : h+numel(sig));
end

function [sacTable, tobiiOnsetUs] = getSaccades(Sfx)
% pull saccade start times (Tobii us) + movie-onset anchor from a _fix.mat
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
