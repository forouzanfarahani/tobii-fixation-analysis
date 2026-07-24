%% THETA (and full TFR) at the first fixation after a cut: face vs non-face
%
%  WHY A SEPARATE SCRIPT
%  computeHGA uses FIR filtering plus Hilbert. That works for high and low
%  gamma but NOT for theta: a 4-8 Hz FIR needs roughly 1 s of filter, which
%  is longer than the whole epoch window, and at the 0.15 s used for gamma
%  the theta filter has stopband gain above 1.0 (it passes out-of-band signal
%  at full amplitude). Any theta computed that way would be meaningless.
%
%  Morlet wavelets are the right tool, and they are what unfold_saccade_theta
%  already uses. The key trick is copied from there: compute the TFR on a
%  PADDED window, then display only the valid centre, so every displayed time
%  point has full wavelet support.
%
%  A 5-cycle wavelet at 4 Hz spans ~1.19 s. With epochWin [-0.3 0.6] and
%  tfrPad 0.75 s each side, every point in the displayed window is covered.
%
%  OUTPUTS, per channel
%    power TFR   : face, non-face, and the contrast
%    theta ITPC  : phase locking in thetaBand, per condition
%  Both are shown because they answer different questions. Your saccade
%  result was a phase reset with little power change; the same could be true
%  here, and a power-only analysis would miss it.
%
%  ############ POWER WARNING, READ BEFORE INTERPRETING ############
%  ITPC has a chance floor that depends on trial count. At n=45-59 the
%  Rayleigh p<.05 threshold is ITPC ~0.22-0.26. For comparison, the
%  saccade-locked theta result in this lab reached ITPC ~0.2-0.25 with
%  N=936, where the threshold was 0.057.
%
%  So a single-condition ITPC here would need to be as large as that entire
%  previous effect just to reach significance, and the CONTRAST needs the
%  difference between two such noisy estimates. Expect this to be
%  underpowered for ITPC. Power may behave better.
%  #################################################################
%
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF,
%  selectContactsByAnatomy, matchRerefLabels.
% -------------------------------------------------------------------------
clear; clc; close all;

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
faceDir  = 'D:\Data\eyetracking_data\face_fix';
fixDir   = 'D:\Data\eyetracking_data\sac_fix';
cutDir   = 'D:\Data\Scene Cuts';
outDir   = 'D:\Data\eyetracking_data\ieeg_theta_cutfix';

%% Settings -----------------------------------------------------------------
subID       = 'NY945';
block       = 2;
movies      = [1 2 3 4 5];
referencing = 'bipolar';
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';

% --- cut filters (same as hga_cutfix_face) --------------------------------
cutTypes      = {'cut'};
sceneCatOnly  = {};
minShotDur    = 1.0;
dropFirstShot = true;

% --- cut -> saccade -> fixation -------------------------------------------
minSacLatency = 0.08;
maxSacLatency = 1.00;
maxSacToFix   = 0.20;
requireSingleSaccade = false;

% --- TFR ------------------------------------------------------------------
% tfrPad is the critical parameter. The TFR is computed on
% [epochWin(1)-tfrPad, epochWin(2)+tfrPad] and then trimmed back to
% epochWin, so every displayed point has full wavelet support. Without it
% the low-frequency edges show a spurious "glow" that looks like signal.
epochWin   = [-0.3 0.6];
tfrPad     = 1.25;          % s. >= half the widest wavelet support:
                            % 5 cycles at 4 Hz spans ~1.19 s, so 0.60 would
                            % suffice; 0.75 matches unfold_saccade_theta.
tfrCycles  = 5;
freqRange  = [2 30];
nFreq      = 30;
thetaBand  = [4 8];
baselineWin= [-0.3 -0.05];  % for dB normalization of power

% --- fixation labels ------------------------------------------------------
ambiguousMode  = 'face';
requireInMovie = true;
fixationOnsetShiftEyeSamples = 3;
eyeTrackerFsHz               = 120;
maxPrevGapSec  = 1.0;

% --- stats ----------------------------------------------------------------
nPerm        = 1000;
clusterAlpha = 0.05;
minTrials    = 15;

if ~exist(outDir,'dir'), mkdir(outDir); end
assert(maxSacLatency <= minShotDur, ...
    'maxSacLatency (%.2f) must be <= minShotDur (%.2f).', maxSacLatency, minShotDur);

% verify the pad actually covers the widest wavelet
widestSupport = 6 * tfrCycles / (2*pi*freqRange(1));
assert(tfrPad >= widestSupport/2, ...
    ['tfrPad (%.2f s) is too small: a %d-cycle wavelet at %g Hz spans ' ...
     '%.2f s, so it needs >= %.2f s of pad each side.'], ...
    tfrPad, tfrCycles, freqRange(1), widestSupport, widestSupport/2);

taskDir   = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
coordFile = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

freqs = logspace(log10(freqRange(1)), log10(freqRange(2)), nFreq);

%% ==========================================================================
%  Per movie: raw data + cut-selected fixations
%  =========================================================================
MV = struct('movieNum',{},'data',{},'faceIdx',{},'nonIdx',{}, ...
            'fs',{},'channels',{},'anatT',{},'srcLab',{},'keepIdx',{});

for mi = 1:numel(movies)
    movieNum = movies(mi);
    fprintf('\n===== movie %d =====\n', movieNum);

    [startSec, endSec, mInfo] = loadMovieWindow(timesDir, subID, block, movieNum);
    fprintf('window [%.1f, %.1f] s (%.1f s)\n', startSec, endSec, mInfo.durationSec);

    edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
    edfPath = fullfile(taskDir, edfName);
    if exist(edfPath,'file') ~= 2
        hits = dir(fullfile(taskDir, '**', edfName));
        if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
        assert(~isempty(hits), 'EDF not found: %s', edfName);
        edfPath = fullfile(hits(1).folder, hits(1).name);
    end

    % Pad must cover the epoch AND the TFR pad, or trials near the movie
    % edge lose wavelet support.
    padSec = max(abs(epochWin)) + tfrPad + 0.5;
    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', padSec, 'ApplyNotch', applyNotch);
    fs = D.fs;
    [data, labels] = ieeg_reref(D.data, D.labels, referencing);

    [wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
        'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
        'Hemisphere', anatHemi, 'Verbose', false);
    [keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
    assert(~isempty(channels), 'No channels matched.');

    % ---- scene cuts ----
    cutFile = fullfile(cutDir, sprintf('updated_block_%d_movie_%d.csv', block, movieNum));
    assert(exist(cutFile,'file')==2, 'cut file not found: %s', cutFile);
    C = readtable(cutFile);
    cutT  = double(C.start_time);
    shotD = double(C.shot_duration);
    ctype = lower(strtrim(getCol(C,'cut_type')));
    scat  = lower(strtrim(getCol(C,'scene_category')));

    keepC = true(numel(cutT),1);
    if dropFirstShot, keepC = keepC & cutT > 0; end
    if ~isempty(cutTypes),     keepC = keepC & ismember(ctype, lower(cutTypes)); end
    keepC = keepC & shotD >= minShotDur;
    if ~isempty(sceneCatOnly), keepC = keepC & ismember(scat, lower(sceneCatOnly)); end

    % ---- fixations ----
    faceStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
    facePath = fullfile(faceDir, [faceStem '_face.csv']);
    assert(exist(facePath,'file')==2, 'face file not found: %s', facePath);
    F = readtable(facePath);
    [~, ord] = sort(double(F.start_tobii_us)); F = F(ord,:);

    onFace = logical(F.on_face); amb = logical(F.ambiguous);
    keepF  = true(height(F),1);
    switch lower(ambiguousMode)
        case 'exclude', keepF = keepF & ~amb;
        case 'face',    onFace(amb) = true;
        case 'nonface', onFace(amb) = false;
        otherwise, error('ambiguousMode must be exclude, face, or nonface.');
    end
    if requireInMovie && ismember('in_movie', F.Properties.VariableNames)
        keepF = keepF & logical(F.in_movie);
    end
    fixT  = double(F.onset_s);
    fixUs = double(F.start_tobii_us);

    % ---- saccades ----
    fixFile = fullfile(fixDir, [faceStem '_fix.mat']);
    assert(exist(fixFile,'file')==2, '_fix.mat not found: %s', fixFile);
    Sfx = load(fixFile);
    assert(isfield(Sfx,'events'), 'no events table in %s', fixFile);
    evTy  = string(Sfx.events.type);
    sacUs = sort(double(Sfx.events.start_tobii_us(evTy == "saccade")));
    sacT  = (sacUs - median(fixUs - fixT*1e6)) / 1e6;

    % ---- cut -> saccade -> fixation ----
    latPerFix = nan(height(F),1);
    cutTsorted = sort(cutT(keepC));
    for c = 1:numel(cutTsorted)
        ct = cutTsorted(c);
        s = find(sacT >= ct + minSacLatency & sacT <= ct + maxSacLatency, 1, 'first');
        if isempty(s), continue; end
        st = sacT(s);
        q = find(keepF & fixT > st, 1, 'first');
        if isempty(q), continue; end
        if fixT(q) - st > maxSacToFix, continue; end
        if any(sacT > st & sacT < fixT(q)), continue; end
        nS = sum(sacT >= ct & sacT < fixT(q));
        if requireSingleSaccade && nS > 1, continue; end
        thisLat = fixT(q) - ct;
        if isnan(latPerFix(q)) || thisLat < latPerFix(q)
            latPerFix(q) = thisLat;
        end
    end
    selIdx = find(~isnan(latPerFix));

    onsetTobiiUs = median(fixUs - fixT*1e6);
    edfSec = tobiiToEDF(fixUs, startSec, onsetTobiiUs, fs);
    locIdx = round((edfSec - D.t(1)) * fs) + 1;
    locIdx = locIdx + round(fixationOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));

    isSel = false(height(F),1); isSel(selIdx) = true;
    faceSel = isSel &  onFace;
    nonSel  = isSel & ~onFace;
    fprintf('selected: %d on-face, %d non-face (from %d cuts)\n', ...
        sum(faceSel), sum(nonSel), numel(cutTsorted));

    MV(end+1) = struct('movieNum',movieNum,'data',data, ...
        'faceIdx',locIdx(faceSel),'nonIdx',locIdx(nonSel), ...
        'fs',fs,'channels',{channels},'anatT',anatT,'srcLab',{srcLab}, ...
        'keepIdx',keepIdx); %#ok<SAGROW>
end

fs       = MV(1).fs;
channels = MV(1).channels;
anatT    = MV(1).anatT;
srcLab   = MV(1).srcLab;
nFaceTot = sum(arrayfun(@(m) numel(m.faceIdx), MV));
nNonTot  = sum(arrayfun(@(m) numel(m.nonIdx),  MV));
fprintf('\nTOTAL: %d on-face, %d non-face\n', nFaceTot, nNonTot);

% ITPC significance floor at this N, so the figure can be read honestly
itpcP05face = sqrt(-log(0.05)/max(nFaceTot,1));
itpcP05non  = sqrt(-log(0.05)/max(nNonTot,1));
fprintf(['ITPC p<.05 threshold: %.3f (face, n=%d), %.3f (non-face, n=%d)\n' ...
         '  For scale: the saccade-theta result reached ~0.20-0.25 at N=936,\n' ...
         '  where the threshold was 0.057.\n'], ...
    itpcP05face, nFaceTot, itpcP05non, nNonTot);

%% Epoch windows ------------------------------------------------------------
% Wide window for computing, narrow window for displaying.
winWide = round((epochWin(1)-tfrPad)*fs) : round((epochWin(2)+tfrPad)*fs);
ttWide  = winWide / fs;
keepT   = ttWide >= epochWin(1) & ttWide <= epochWin(2);
tt      = ttWide(keepT);
baseMask= tt >= baselineWin(1) & tt <= baselineWin(2);
assert(any(baseMask), 'baselineWin does not overlap epochWin.');

%% Per-channel TFR ----------------------------------------------------------
R = struct('channel',{},'anatStr',{},'tt',{},'freqs',{}, ...
    'powFace',{},'powNon',{},'itpcFace',{},'itpcNon',{}, ...
    'thetaFace',{},'thetaNon',{},'clusters',{},'nFace',{},'nNon',{});

for kc = 1:numel(channels)
    faceW = []; nonW = [];
    for mi = 1:numel(MV)
        sig = MV(mi).data(MV(mi).keepIdx(kc), :);
        if all(~isfinite(sig)), continue; end
        faceW = [faceW; cutEpochs(sig, MV(mi).faceIdx, winWide)]; %#ok<AGROW>
        nonW  = [nonW;  cutEpochs(sig, MV(mi).nonIdx,  winWide)]; %#ok<AGROW>
    end
    if size(faceW,1) < minTrials || size(nonW,1) < minTrials
        warning('Channel "%s": too few epochs (%d/%d) - skipping', ...
            channels{kc}, size(faceW,1), size(nonW,1));
        continue
    end

    ar = anatT(ismember(anatT.label, srcLab{kc}), :);
    if isempty(ar), anatStr = '';
    else
        anatStr = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    % Complex TFR on the WIDE window, then trim to the display window.
    cfF = morletTFR(faceW, fs, freqs, tfrCycles);   % trials x freq x timeWide
    cfN = morletTFR(nonW,  fs, freqs, tfrCycles);
    cfF = cfF(:,:,keepT);
    cfN = cfN(:,:,keepT);

    % power, dB relative to the pre-event baseline of the SAME condition
    pF = squeeze(mean(abs(cfF).^2, 1));
    pN = squeeze(mean(abs(cfN).^2, 1));
    pF = 10*log10(pF ./ mean(pF(:,baseMask),2));
    pN = 10*log10(pN ./ mean(pN(:,baseMask),2));

    % ITPC
    iF = squeeze(abs(mean(exp(1i*angle(cfF)), 1)));
    iN = squeeze(abs(mean(exp(1i*angle(cfN)), 1)));

    % theta-band single-trial power, for the cluster test
    thIdx = freqs >= thetaBand(1) & freqs <= thetaBand(2);
    tF = squeeze(mean(abs(cfF(:,thIdx,:)).^2, 2));   % trials x time
    tN = squeeze(mean(abs(cfN(:,thIdx,:)).^2, 2));
    tF = 10*log10(tF ./ mean(tF(:,baseMask),2));
    tN = 10*log10(tN ./ mean(tN(:,baseMask),2));

    cl = clusterPermTest(tF, tN, nPerm, clusterAlpha);
    nSig = sum([cl.p] < 0.05);
    fprintf('%-10s face n=%d, non n=%d - %d theta cluster(s)\n', ...
        channels{kc}, size(faceW,1), size(nonW,1), nSig);

    R(end+1) = struct('channel',channels{kc},'anatStr',anatStr,'tt',tt, ...
        'freqs',freqs,'powFace',pF,'powNon',pN,'itpcFace',iF,'itpcNon',iN, ...
        'thetaFace',tF,'thetaNon',tN,'clusters',cl, ...
        'nFace',size(faceW,1),'nNon',size(nonW,1)); %#ok<SAGROW>
end

assert(~isempty(R), 'No channel produced a usable TFR.');

%% Save FIRST ---------------------------------------------------------------
% Deliberately before plotting: a figure bug must never discard the TFR
% compute, which is the expensive part. (Same reason unfold_saccade_theta
% reorders its save.)
stem = sprintf('%s_b%d_m%s_cutfix_theta', subID, block, strjoin(string(movies),'-'));
save(fullfile(outDir,[stem '.mat']), 'R','channels','anatT','srcLab', ...
    'referencing','movies','epochWin','tfrPad','tfrCycles','freqs', ...
    'thetaBand','baselineWin','nFaceTot','nNonTot','itpcP05face','itpcP05non');
fprintf('Saved -> %s\n', fullfile(outDir,[stem '.mat']));

%% Figure 1: theta time course + cluster test -------------------------------
nCh = numel(R); nCol = 3; nRow = ceil(nCh/nCol);
figure('Color','w','Position',[40 40 470*nCol 320*nRow]);
tl = tiledlayout(nRow, nCol, 'TileSpacing','compact','Padding','compact');
for i = 1:nCh
    ax = nexttile(tl); hold(ax,'on');
    r = R(i);
    mF = mean(r.thetaFace,1); sF = std(r.thetaFace,0,1)/sqrt(size(r.thetaFace,1));
    mN = mean(r.thetaNon,1);  sN = std(r.thetaNon,0,1)/sqrt(size(r.thetaNon,1));
    fill(ax,[r.tt fliplr(r.tt)],[mF+sF fliplr(mF-sF)],[0.80 0.20 0.20], ...
        'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off');
    fill(ax,[r.tt fliplr(r.tt)],[mN+sN fliplr(mN-sN)],[0.20 0.40 0.75], ...
        'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off');
    hf = plot(ax, r.tt, mF, 'Color',[0.80 0.20 0.20],'LineWidth',1.6);
    hn = plot(ax, r.tt, mN, 'Color',[0.20 0.40 0.75],'LineWidth',1.6);
    yl = ylim(ax);
    for k = 1:numel(r.clusters)
        if r.clusters(k).p < 0.05
            rr = r.clusters(k).range; xr = r.tt(rr(1):rr(2));
            patch(ax,[xr fliplr(xr)], ...
                [repmat(yl(1),1,numel(xr)) repmat(yl(2),1,numel(xr))], ...
                [1 0.85 0.2],'FaceAlpha',0.3,'EdgeColor','none','HandleVisibility','off');
        end
    end
    xline(ax,0,'k--'); yline(ax,0,'-','Color',[.8 .8 .8]); grid(ax,'on');
    title(ax, sprintf('%s (n=%d/%d)', r.channel, r.nFace, r.nNon),'Interpreter','none');
    if i==1, legend(ax,[hf hn],{'on-face','non-face'},'Location','best','FontSize',7); end
end
xlabel(tl,'time from fixation onset (s)');
ylabel(tl, sprintf('%g-%g Hz power (dB vs baseline)', thetaBand(1), thetaBand(2)));
title(tl, {sprintf('%s b%d movies %s - THETA at first fixation after a cut, %s', ...
    subID, block, mat2str(movies), referencing), ...
    sprintf('%d-cycle Morlet, tfrPad %.2f s | n_{face}=%d n_{non}=%d', ...
    tfrCycles, tfrPad, nFaceTot, nNonTot)}, 'Interpreter','tex');

png1 = fullfile(outDir, [stem '_timecourse.png']);
try, exportgraphics(gcf, png1, 'Resolution',150); catch, print(gcf, png1, '-dpng'); end

%% Figure 2: TFR contrast + ITPC, per channel -------------------------------
figure('Color','w','Position',[60 60 480*nCol 340*nRow]);
tl2 = tiledlayout(nRow, nCol, 'TileSpacing','compact','Padding','compact');
for i = 1:nCh
    ax = nexttile(tl2);
    r = R(i);
    imagesc(ax, r.tt, 1:numel(r.freqs), r.powFace - r.powNon);
    set(ax,'YDir','normal');
    yt = round(linspace(1,numel(r.freqs),6));
    set(ax,'YTick',yt,'YTickLabel',round(r.freqs(yt)));
    % Colour axis: this MATLAB build rejects the two-argument handle form of
    % clim/caxis on tiledlayout axes (the same bug documented for
    % make_deck_figures.m). Make the axes current and call with no handle.
    cmax = max(abs(r.powFace(:) - r.powNon(:)));
    if cmax > 0 && isfinite(cmax)
        setClim(ax, [-cmax cmax]);
    end
    hold(ax,'on'); xline(ax,0,'k--','LineWidth',1);
    yline(ax, find(r.freqs>=thetaBand(1),1,'first'), 'k:');
    yline(ax, find(r.freqs<=thetaBand(2),1,'last'),  'k:');
    title(ax, r.channel, 'Interpreter','none');
    colorbar(ax);
end
xlabel(tl2,'time from fixation onset (s)'); ylabel(tl2,'frequency (Hz)');
title(tl2, sprintf('%s b%d - power contrast (face minus non-face), dB', subID, block), ...
    'Interpreter','none');
png2 = fullfile(outDir, [stem '_tfr.png']);
try, exportgraphics(gcf, png2, 'Resolution',150); catch, print(gcf, png2, '-dpng'); end

fprintf('Figures -> %s\n           %s\n', png1, png2);

%% ======================= local functions ================================
function setClim(ax, lims)
% Set the colour axis on a tiledlayout axes.
%
% Some MATLAB builds reject the two-argument handle form clim(ax,[lo hi]) on
% axes created by nexttile, raising "Incorrect handle". Both clim and caxis
% fail the same way, so a try/catch between them does not help. Making the
% axes current and calling with no handle works on every version tested.
% The property set is the last resort and needs no toolbox or version check.
try
    old = get(0,'CurrentFigure');
    figure(ancestor(ax,'figure'));
    axes(ax); %#ok<LAXES>
    try
        clim(lims);
    catch
        caxis(lims); %#ok<CAXIS>
    end
    if ~isempty(old) && isgraphics(old), figure(old); end
catch
    % Direct property set: equivalent to clim/caxis, no version dependence.
    try, set(ax, 'CLim', lims); catch, end
end
end

function cf = morletTFR(ep, fs, freqs, nCycles)
% Complex Morlet convolution. ep: trials x time. Returns trials x freq x time.
% Convolution is done in the frequency domain on the whole epoch, so the
% caller must supply a PADDED epoch and trim afterwards.
[nTr, nT] = size(ep);
nConv = nT + nT - 1;
nConv = 2^nextpow2(nConv);
cf = zeros(nTr, numel(freqs), nT);
epF = fft(ep, nConv, 2);
t = (-nT/2:nT/2-1)/fs;
for fi = 1:numel(freqs)
    f = freqs(fi);
    s = nCycles / (2*pi*f);
    w = exp(2*1i*pi*f*t) .* exp(-t.^2/(2*s^2));
    w = w / sqrt(sum(abs(w).^2));
    wF = fft(w, nConv);
    c  = ifft(epF .* wF, [], 2);
    half = floor(nT/2);
    cf(:,fi,:) = c(:, half+1 : half+nT);
end
end

function ep = cutEpochs(sig, idx, win)
n = numel(idx); L = numel(sig);
ep = nan(n, numel(win)); ok = false(n,1);
for it = 1:n
    s = idx(it) + win;
    if s(1) < 1 || s(end) > L, continue; end
    e = sig(s);
    if any(~isfinite(e)), continue; end
    ep(it,:) = e; ok(it) = true;
end
ep = ep(ok,:);
end

function v = getCol(T, name)
if ismember(name, T.Properties.VariableNames)
    c = T.(name);
    if isnumeric(c), v = repmat({''}, height(T),1); else, v = cellstr(string(c)); end
else
    v = repmat({''}, height(T),1);
end
end

function cl = clusterPermTest(A, B, nPerm, alpha)
nA = size(A,1); nB = size(B,1); allD = [A; B];
tThr = tinv(1 - alpha/2, nA + nB - 2);
obs  = findClusters(twoSampleT(A,B), tThr);
if isempty(obs), cl = struct('range',{},'mass',{},'p',{}); return; end
nullMax = zeros(nPerm,1);
for pI = 1:nPerm
    idx = randperm(nA + nB);
    c = findClusters(twoSampleT(allD(idx(1:nA),:), allD(idx(nA+1:end),:)), tThr);
    if isempty(c), nullMax(pI)=0; else, nullMax(pI)=max(abs([c.mass])); end
end
cl = obs;
for i = 1:numel(cl)
    cl(i).p = (sum(nullMax >= abs(cl(i).mass)) + 1) / (nPerm + 1);
end
end

function t = twoSampleT(A,B)
sp = sqrt(var(A,0,1)/size(A,1) + var(B,0,1)/size(B,1));
t = (mean(A,1)-mean(B,1)) ./ sp; t(sp==0)=0;
end

function c = findClusters(t, thr)
supra = abs(t) > thr; c = struct('range',{},'mass',{},'p',{});
i=1; n=numel(t);
while i <= n
    if supra(i)
        j=i; while j<=n && supra(j), j=j+1; end
        c(end+1) = struct('range',[i j-1],'mass',sum(t(i:j-1)),'p',NaN); %#ok<AGROW>
        i=j;
    else, i=i+1; end
end
end
