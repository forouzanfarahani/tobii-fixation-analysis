%% Unfold: separate the CUT response from the FIXATION response
%
%  THE PROBLEM THIS SOLVES
%  Every previous version of this contrast has been confounded by the scene
%  cut. Locking to fixation onset means the cut-evoked novelty response sits
%  somewhere before t=0, at an offset that varies trial to trial (the
%  cut-to-fixation latency). If that latency differs between face and
%  non-face trials, the cut response does not cancel in the contrast. It was
%  measured differing at p=0.014 in NY961.
%
%  Restricting to the first fixation after a cut made the cut common to all
%  trials but not commonly ALIGNED, so it did not fix the problem. It also
%  threw away most fixations, leaving ~45 face trials.
%
%  Deconvolution separates the two by construction. Cuts and fixations are
%  modelled as different event types on the continuous signal, each with its
%  own kernel:
%
%      cut       : y ~ 1
%      fixation  : y ~ 1 + isFace + spl(isiPre, df)
%
%  The cut kernel absorbs the novelty response. The isFace term on the
%  fixation kernel is then the face response with the cut contribution
%  removed. And because this uses ALL fixations rather than only the first
%  after each cut, N goes back up: NY961 had 387 face / 657 non-face across
%  three movies, versus 45 / 94 for the cut-selected version.
%
%  WHY CUT AND FIXATION SEPARATE CLEANLY
%  Deconvolution needs the event types to be temporally decorrelated. A cut
%  triggers a saccade, so cuts and the fixations following them ARE
%  correlated. But there are ~130 cuts against thousands of fixations, so
%  the vast majority of fixations are spontaneous and unrelated to any cut.
%  That is what makes the design identifiable. The script reports the
%  cut-to-fixation interval distribution so you can check this holds.
%
%  OPTIONAL SACCADE KERNEL
%  Saccades can be added as a third event type. In free viewing each saccade
%  is followed by a fixation at a near-constant lag (~58 ms measured here),
%  so saccade and fixation regressors are strongly collinear and adding both
%  may destabilise the fit. Off by default; the ridge ordering check will
%  flag trouble if you turn it on.
%
%  ############ STILL EXPLORATORY ############
%  This removes a specific confound. It does not remove the multiple
%  comparisons problem, and it does not make one subject a test. Read the
%  shape, then pool across subjects.
%  ##########################################
%
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  selectContactsByAnatomy, matchRerefLabels.
%  Requires: Unfold toolbox on the path.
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
fixDir   = 'D:\Data\eyetracking_data\sac_fix';   % _fix.mat, for saccades
cutDir   = 'D:\Data\Scene Cuts';                  % updated_block_<B>_movie_<M>.csv
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_unfold_face';

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
movies      = [1 2 3 4 5];                  % vector to pool once more movies are labelled
referencing = 'bipolar';          % the saccade control showed CMR is
                                  % artifact-dominated at t=0 for HGA
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';

% --- Unfold design --------------------------------------------------------
ufWin        = [-0.3 0.6];        % deconvolution window (s)
ridgeLambda  = 2.0;               % multiple of mean(diag(XtX)); 0.3-3 sane.
                                  % Matches unfold_saccade_theta. With few
                                  % trials, more shrinkage is safer.
isiSplineDf  = 4;                 % Unfold requires df >= 4 (its default_spline
                                  % asserts at least 4 splines). LOWERED from
                                  % the 5 used for saccades: each basis costs a
                                  % predictor, and at ~63 face trials df=5
                                  % leaves ~10 trials per predictor.
                                  %
                                  % Set to [] to drop the spline and fit
                                  % y ~ 1 + isFace. That is NOT the same as
                                  % skipping deconvolution: the time-expanded
                                  % design still removes overlap between
                                  % neighbouring fixations. The spline only
                                  % additionally absorbs systematic ISI
                                  % structure. At this N the spline may cost
                                  % more variance than it removes bias, so
                                  % RUN IT BOTH WAYS and compare. If the
                                  % waveform barely changes, the spline is not
                                  % doing much and the simpler fit is better.

% --- event types in the design -------------------------------------------
modelCut     = true;    % give scene cuts their own kernel. This is the point
                        % of the script: it absorbs the cut-evoked novelty
                        % response so it cannot leak into the isFace term.
modelSaccade = false;   % give saccades their own kernel too. OFF by default:
                        % each saccade is followed by a fixation at a nearly
                        % fixed lag (~58 ms), so the two regressors are
                        % strongly collinear and the fit can destabilise.
                        % If turned on, watch the ridge ordering check.
cutTypes     = {'cut','zoom in','zoom out'}; % which cut_type values count as a cut event.
                        % {} = all. Fades and zooms are not instantaneous,
                        % so 'cut' only is the principled choice.

usePrevIsFace = true;             % add prevIsFace as a predictor.
                                  %
                                  % WHY. The ISI spline models WHEN the
                                  % previous fixation was, not WHAT it was.
                                  % Face fixations cluster in time
                                  % (P(face|prev face) = 0.51 vs
                                  % P(face|prev non-face) = 0.14 on movie 2),
                                  % so the preceding event is more often also
                                  % a face and its response leaks into the
                                  % current estimate. That is the most likely
                                  % source of the structure that remains
                                  % BEFORE t=0 in the deconvolved betas, which
                                  % should be flat if overlap were fully
                                  % handled.
                                  %
                                  % WHAT THIS IS NOT. Adding prevIsFace as a
                                  % main effect assumes the previous
                                  % fixation's contribution is additive and
                                  % time-locked to the CURRENT fixation. The
                                  % stricter approach models the previous
                                  % fixation as its own event type with its
                                  % own kernel. This is the cheap version and
                                  % a direct test of the carry-over
                                  % hypothesis, not a full solution.
                                  %
                                  % HOW TO READ IT. If the pre-t=0 structure
                                  % flattens when this is on, carry-over was
                                  % the cause. If it does not, look elsewhere
                                  % (fixation onset timing, or something
                                  % genuinely anticipatory).

% --- HGA ------------------------------------------------------------------
hgaFreqs    = 70:10:150;
filterDur   = 0.15;
bandNorm    = 'logz';

% --- fixation selection ---------------------------------------------------
ambiguousMode  = 'face';
requireInMovie = true;
fixationOnsetShiftEyeSamples = 3;     % ClusterFix early-detection correction
eyeTrackerFsHz               = 120;
maxPrevGapSec  = 1.0;             % gap beyond which the previous fixation is
                                  % treated as absent for prevIsFace (blink or
                                  % tracking loss, nothing recent to carry over)

% --- bootstrap for the CI -------------------------------------------------
% Unfold gives point estimates. To show honest uncertainty at this N, refit
% on trial-resampled data. This is the part that makes the wide bands visible
% instead of leaving a smooth line that looks more certain than it is.
%
% COST WARNING. Each iteration refits the whole time-expanded design. At
% ufWin=[-0.3 0.6], fs=2048 and isiSplineDf=4 the design has ~9200 columns,
% so XtX is ~0.44 GB and one Cholesky is ~134 Gflop. Budget roughly the
% single-fit time multiplied by nBoot. Run with nBoot=0 first to see how
% long one fit takes, then decide.
nBoot       = 0;                  % 0 = skip (recommended for the first run)

assert(~isempty(which('uf_designmat')), ...
    'Unfold toolbox not on the path. addpath(genpath(<unfold dir>)) first.');

if ~exist(outDir,'dir'), mkdir(outDir); end

%% ==========================================================================
%  Per-movie: load, HGA, fixation events
%  =========================================================================
taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
coordFile = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

MV = struct('movieNum',{},'hga',{},'ev',{},'cutLat',{},'sacLat',{}, ...
            'fs',{},'channels',{},'anatT',{},'srcLab',{});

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

    % PadSec must cover the deconvolution reach so events near the movie edge
    % still have modelled support.
    padSec = max(1, max(abs(ufWin)) + 0.5);
    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', padSec, 'ApplyNotch', applyNotch);
    fs = D.fs;
    [data, labels] = ieeg_reref(D.data, D.labels, referencing);

    [wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
        'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
        'Hemisphere', anatHemi, 'Verbose', false);
    [keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
    assert(~isempty(channels), 'No channels matched.');
    fprintf('%d channels: %s\n', numel(channels), strjoin(channels,' '));

    % ---- HGA on the continuous trace, per channel ----
    nCh = numel(channels);
    HGA = nan(nCh, size(data,2));
    for kc = 1:nCh
        sig = data(keepIdx(kc), :);
        if all(~isfinite(sig)), continue; end
        HGA(kc,:) = computeHGA(sig, fs, 'freqs', hgaFreqs, ...
            'filterDur', filterDur, 'bandNorm', bandNorm);
    end

    % Unfold cannot take NaN. computeHGA NaNs the filter transients at each
    % end; those sit inside the pad, so trim rather than interpolate.
    okCols = all(isfinite(HGA), 1);
    firstOK = find(okCols, 1, 'first'); lastOK = find(okCols, 1, 'last');
    assert(~isempty(firstOK), 'HGA is all NaN.');
    if any(~okCols(firstOK:lastOK))
        % interior NaN (bad samples) -> interpolate, Unfold needs finite data
        for kc = 1:nCh
            b = ~isfinite(HGA(kc,:));
            if any(b)
                idx = 1:size(HGA,2);
                HGA(kc,b) = interp1(idx(~b), HGA(kc,~b), idx(b), 'linear', 'extrap');
            end
        end
    end
    tOffsetSec = D.t(1) + (firstOK-1)/fs;      % absolute time of trimmed col 1
    HGA = HGA(:, firstOK:lastOK);
    fprintf('HGA trimmed to %d samples (dropped %d edge samples)\n', ...
        size(HGA,2), numel(okCols) - (lastOK-firstOK+1));

    % ---- fixation events ----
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

    tStartUs = double(F.start_tobii_us);
    onsetTobiiUs = median(tStartUs - F.onset_s*1e6);
    edfSec = tobiiToEDF(tStartUs, startSec, onsetTobiiUs, fs);

    % PREVIOUS fixation's label, computed on the FULL sorted list BEFORE any
    % filtering. Taking it after filtering would give the previous SURVIVING
    % fixation, which can be several fixations back; the brain responded to
    % whatever actually preceded, whether or not we analyze that trial.
    prevIsFace = [false; onFace(1:end-1)];
    prevGapSec = [Inf;  diff(tStartUs)/1e6];
    % A very long gap means a blink or tracking loss, so the preceding
    % fixation is too far back to be carrying over. Code those as 0 rather
    % than dropping the trial: dropping would cost trials we cannot spare,
    % and 0 (= "not a face") is the correct value for "nothing recent".
    prevIsFace(prevGapSec > maxPrevGapSec) = false;

    % index into the TRIMMED HGA
    locIdx = round((edfSec - tOffsetSec) * fs) + 1;
    shiftS = round(fixationOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));
    locIdx = locIdx + shiftS;

    inRange = locIdx >= 1 & locIdx <= size(HGA,2);
    keepF   = keepF & inRange;

    lat  = locIdx(keepF);
    isFc = onFace(keepF);
    pFc  = prevIsFace(keepF);

    % isiPre on the KEPT events, in seconds
    [lat, so] = sort(lat(:)); isFc = isFc(so); pFc = pFc(so);
    isiPre = [NaN; diff(lat)]/fs;
    isiPre(isnan(isiPre)) = median(isiPre, 'omitnan');

    fprintf('fixations: %d on-face, %d non-face (prev-face: %d)\n', ...
        sum(isFc), sum(~isFc), sum(pFc));

    % ---- CUT events -------------------------------------------------------
    % Same clock as the fixations: cut start_time is seconds from movie
    % onset, and onset_s in the face table is too.
    cutLat = [];
    if modelCut
        cutFile = fullfile(cutDir, sprintf('updated_block_%d_movie_%d.csv', ...
            block, movieNum));
        assert(exist(cutFile,'file')==2, 'cut file not found: %s', cutFile);
        Ct = readtable(cutFile);
        cutT = double(Ct.start_time);
        if ~isempty(cutTypes)
            ctype = lower(strtrim(getCol(Ct,'cut_type')));
            keepC = ismember(ctype, lower(cutTypes));
        else
            keepC = true(numel(cutT),1);
        end
        keepC = keepC & cutT > 0;      % start_time 0 is movie onset, not a cut
        cutT  = sort(cutT(keepC));

        % cut time -> sample index in the TRIMMED HGA. Cuts are in movie
        % seconds; edfSec for fixations was startSec + offset, so the same
        % mapping applies: movie second t is EDF second startSec + t.
        cutIdx = round((startSec + cutT - tOffsetSec) * fs) + 1;
        cutLat = cutIdx(cutIdx >= 1 & cutIdx <= size(HGA,2));
        cutLat = sort(cutLat(:));
        fprintf('cuts: %d modelled as their own event type\n', numel(cutLat));
    end

    % ---- SACCADE events ---------------------------------------------------
    sacLat = [];
    if modelSaccade
        fixFile = fullfile(fixDir, [faceStem '_fix.mat']);
        assert(exist(fixFile,'file')==2, '_fix.mat not found: %s', fixFile);
        Sfx = load(fixFile);
        assert(isfield(Sfx,'events'), 'no events table in %s', fixFile);
        evTy  = string(Sfx.events.type);
        sacUs = sort(double(Sfx.events.start_tobii_us(evTy == "saccade")));
        sacSec = tobiiToEDF(sacUs, startSec, onsetTobiiUs, fs);
        sIdx  = round((sacSec - tOffsetSec) * fs) + 1;
        sacLat = sIdx(sIdx >= 1 & sIdx <= size(HGA,2));
        sacLat = sort(sacLat(:));
        fprintf('saccades: %d modelled as their own event type\n', numel(sacLat));
    end

    % ---- identifiability check -------------------------------------------
    % Deconvolution can only separate cut and fixation kernels if most
    % fixations are NOT locked to a cut. Report the fraction that fall
    % shortly after one: if that is high, the two regressors are collinear
    % and the isFace estimate will be unstable.
    if modelCut && ~isempty(cutLat)
        nearCut = 0; win1 = round(1.0*fs);
        for q = 1:numel(lat)
            if any(lat(q) - cutLat >= 0 & lat(q) - cutLat <= win1)
                nearCut = nearCut + 1;
            end
        end
        pct = 100*nearCut/max(numel(lat),1);
        fprintf('  %.0f%% of fixations fall within 1 s after a cut\n', pct);
        if pct > 40
            warning(['%.0f%% of fixations follow a cut within 1 s. Cut and ' ...
                     'fixation regressors may be too collinear to separate ' ...
                     'cleanly.'], pct);
        end
    end

    MV(end+1) = struct('movieNum',movieNum,'hga',HGA, ...
        'ev',struct('lat',lat,'isFace',isFc,'prevIsFace',pFc,'isiPre',isiPre), ...
        'cutLat',cutLat,'sacLat',sacLat, ...
        'fs',fs,'channels',{channels},'anatT',anatT,'srcLab',{srcLab}); %#ok<SAGROW>
end

fs       = MV(1).fs;
channels = MV(1).channels;
anatT    = MV(1).anatT;
srcLab   = MV(1).srcLab;

nFaceTot = sum(arrayfun(@(m) sum(m.ev.isFace),  MV));
nNonTot  = sum(arrayfun(@(m) sum(~m.ev.isFace), MV));
fprintf('\nTOTAL: %d on-face, %d non-face fixations across %d movie(s)\n', ...
    nFaceTot, nNonTot, numel(MV));

% Parameter-count sanity check. This is the number that decides whether to
% trust anything below.
nBasisApprox = numel(round(ufWin(1)*fs):round(ufWin(2)*fs));
nPredApprox = 2;                           % intercept + isFace
if usePrevIsFace,        nPredApprox = nPredApprox + 1; end
if ~isempty(isiSplineDf), nPredApprox = nPredApprox + (isiSplineDf - 1); end
fprintf(['Design: ~%d predictors x %d time points. Face trials per predictor ' ...
         '= %.1f\n'], nPredApprox, nBasisApprox, nFaceTot/nPredApprox);
if nFaceTot < 100
    warning(['Only %d on-face fixations. The condition beta will be poorly ' ...
             'constrained. Treat the output as a shape preview, not a result.'], nFaceTot);
end

%% ==========================================================================
%  Fit
%  =========================================================================
fprintf('\nFitting Unfold...\n');
[betaFace, betaInt, rerpT, betaPrev, betaCut] = fitUnfoldFace(MV, channels, fs, ufWin, ...
    ridgeLambda, isiSplineDf, usePrevIsFace, modelCut, modelSaccade, cutTypes);

%% Bootstrap CI (optional) --------------------------------------------------
bootBand = [];
if nBoot > 0
    fprintf('Bootstrapping (%d iterations)...\n', nBoot);
    nCh = numel(channels);
    bootAll = nan(nBoot, nCh, numel(rerpT));
    for b = 1:nBoot
        if mod(b,20)==0, fprintf('  %d/%d\n', b, nBoot); end
        MVb = MV;
        for mi = 1:numel(MVb)
            n = numel(MVb(mi).ev.lat);
            pick = randi(n, n, 1);
            [lb, so] = sort(MVb(mi).ev.lat(pick));
            MVb(mi).ev.lat        = lb;
            MVb(mi).ev.isFace     = MVb(mi).ev.isFace(pick(so));
            MVb(mi).ev.prevIsFace = MVb(mi).ev.prevIsFace(pick(so));
            ii = [NaN; diff(lb)]/MVb(mi).fs;
            ii(isnan(ii)) = median(ii,'omitnan');
            MVb(mi).ev.isiPre = ii;
        end
        try
            bf = fitUnfoldFace(MVb, channels, fs, ufWin, ridgeLambda, ...
                isiSplineDf, usePrevIsFace, modelCut, modelSaccade, cutTypes, true);
            bootAll(b,:,:) = bf;
        catch
            % a resample can be degenerate (e.g. all one condition); skip it
        end
    end
    bootBand = squeeze(prctile(bootAll, [2.5 97.5], 1));   % 2 x chan x time
end

%% Pre-t=0 flatness check ---------------------------------------------------
% A deconvolved beta should be near zero BEFORE the event, because earlier
% signal has already been assigned to earlier events. Residual structure there
% means the model has not absorbed the overlap. This quantifies it so you do
% not have to judge by eye, and so the with/without prevIsFace runs are
% directly comparable.
preM  = rerpT < -0.05;
postM = rerpT > 0.05 & rerpT < 0.5;
fprintf('\n=========== PRE-t=0 FLATNESS (isFace beta) ===========\n');
fprintf('%-10s  RMS(pre)   RMS(post)   ratio   RMS(cut)\n', 'channel');
rmsOf = @(x) sqrt(mean(x(:).^2));   % avoids the Signal Processing rms()
for kc = 1:numel(channels)
    rPre  = rmsOf(betaFace(kc,preM));
    rPost = rmsOf(betaFace(kc,postM));
    if modelCut && ~all(isnan(betaCut(kc,:)))
        rCut = rmsOf(betaCut(kc,postM));   % size of what the cut kernel absorbed
    else
        rCut = NaN;
    end
    fprintf('%-10s  %8.4f   %8.4f   %5.2f   %8.4f\n', ...
        channels{kc}, rPre, rPost, rPre/rPost, rCut);
end
fprintf('-----------------------------------------------------\n');
fprintf(['ratio near 0 = clean (pre-event flat, effect after the event)\n' ...
         'ratio near 1 or above = the pre-event period carries as much\n' ...
         'structure as the post-event period, so overlap is NOT resolved.\n']);
fprintf('Compare this table with and without usePrevIsFace.\n');
fprintf('=====================================================\n\n');

%% Figure -------------------------------------------------------------------
nCh = numel(channels);
nCol = 3; nRow = ceil(nCh/nCol);
figure('Color','w','Position',[40 40 470*nCol 310*nRow]);
tl = tiledlayout(nRow, nCol, 'TileSpacing','compact','Padding','compact');

for kc = 1:nCh
    ax = nexttile(tl); hold(ax,'on');
    if ~isempty(bootBand)
        lo = squeeze(bootBand(1,kc,:))'; hi = squeeze(bootBand(2,kc,:))';
        fill(ax, [rerpT fliplr(rerpT)], [hi fliplr(lo)], [0.85 0.30 0.20], ...
            'FaceAlpha',0.15, 'EdgeColor','none', 'HandleVisibility','off');
    end
    plot(ax, rerpT, betaFace(kc,:), 'Color',[0.85 0.30 0.20], 'LineWidth',1.7);
    if modelCut && ~all(isnan(betaCut(kc,:)))
        % The cut kernel. Shown so you can see what the model absorbed: a
        % large cut response alongside a flat isFace kernel is the expected
        % outcome if the earlier fixation-locked effects were cut-driven.
        plot(ax, rerpT, betaCut(kc,:), 'Color',[0.20 0.55 0.35], ...
            'LineWidth',1.1, 'LineStyle','-.');
    end
    if usePrevIsFace && ~all(isnan(betaPrev(kc,:)))
        % The carry-over term, shown so you can see WHAT it absorbed. If this
        % is large before t=0 while isFace is flat there, the model has
        % assigned the pre-fixation structure to the previous event, which is
        % the intended behaviour.
        plot(ax, rerpT, betaPrev(kc,:), 'Color',[0.35 0.45 0.55], ...
            'LineWidth',1.1, 'LineStyle','--');
    end
    xline(ax,0,'k--'); yline(ax,0,'-','Color',[.75 .75 .75]);
    grid(ax,'on');
    ar = anatT(ismember(anatT.label, srcLab{kc}), :);
    if isempty(ar), ttl = channels{kc};
    else, ttl = sprintf('%s  (%s)', channels{kc}, strjoin(unique(ar.group)','/')); end
    title(ax, ttl, 'Interpreter','none');
    if kc == 1
        lg = {'isFace'};
        if modelCut && ~all(isnan(betaCut(kc,:))), lg{end+1} = 'cut kernel'; end
        if usePrevIsFace, lg{end+1} = 'prevIsFace'; end
        legend(ax, lg, 'Location','best', 'FontSize',7);
    end
end
xlabel(tl, 'time from fixation onset (s)');
ylabel(tl, 'deconvolved \Delta HGA (face - non-face)');
terms = {'1','isFace'};
if usePrevIsFace, terms{end+1} = 'prevIsFace'; end
evStr = 'fix';
if modelCut,     evStr = [evStr '+cut']; end
if modelSaccade, evStr = [evStr '+sac']; end
if isempty(isiSplineDf)
    formulaStr = ['y ~ ' strjoin(terms,' + ') '  (no ISI spline)'];
else
    terms{end+1} = sprintf('spl(isiPre,%d)', isiSplineDf);
    formulaStr = ['y ~ ' strjoin(terms,' + ')];
end
title(tl, {sprintf('%s b%d movie(s) %s - Unfold face contrast, %s', ...
        subID, block, mat2str(movies), referencing), ...
        sprintf('%s | events: %s | lambda=%.1f | n_{face}=%d n_{non}=%d', ...
        formulaStr, evStr, ridgeLambda, nFaceTot, nNonTot), ...
        'EXPLORATORY: underpowered at this N, read the shape only'}, ...
    'Interpreter','tex');

if isempty(isiSplineDf), splTag = 'nospl'; else, splTag = sprintf('spl%d', isiSplineDf); end
if usePrevIsFace, prevTag = '_prev'; else, prevTag = ''; end
if modelCut,     prevTag = [prevTag '_cut']; end
if modelSaccade, prevTag = [prevTag '_sac']; end
stem = sprintf('%s_b%d_m%s_unfold_face_%s%s', ...
    subID, block, strjoin(string(movies),'-'), splTag, prevTag);

png = fullfile(outDir, [stem '.png']);
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
fprintf('Figure -> %s\n', png);

outMat = fullfile(outDir, [stem '.mat']);
save(outMat, 'betaFace','betaInt','betaPrev','betaCut','rerpT','bootBand','channels','anatT', ...
    'srcLab','referencing','ufWin','ridgeLambda','isiSplineDf','usePrevIsFace', ...
    'modelCut','modelSaccade','cutTypes', ...
    'maxPrevGapSec','nFaceTot','nNonTot','movies','ambiguousMode');
fprintf('Saved -> %s\n', outMat);

%% ======================= local functions ================================
function v = getCol(T, name)
% Return a cellstr column, or empty strings if the column is absent.
if ismember(name, T.Properties.VariableNames)
    c = T.(name);
    if isnumeric(c), v = repmat({''}, height(T),1); else, v = cellstr(string(c)); end
else
    v = repmat({''}, height(T),1);
end
end

function [betaFace, betaInt, rerpT, betaPrev, betaCut] = fitUnfoldFace(MV, channels, fs, ufWin, ...
    ridgeLambda, isiSplineDf, usePrevIsFace, modelCut, modelSaccade, cutTypes, quiet)
% Fit per movie, then average betas across movies weighted by trial count.
if nargin < 7  || isempty(usePrevIsFace), usePrevIsFace = false; end
if nargin < 8  || isempty(modelCut),      modelCut      = false; end
if nargin < 9  || isempty(modelSaccade),  modelSaccade  = false; end
if nargin < 10, cutTypes = {'cut'}; end
if nargin < 11, quiet = false; end
nCh = numel(channels);

accFace = []; accInt = []; accPrev = []; accCut = []; wsum = 0; rerpT = [];

for mi = 1:numel(MV)
    ev  = MV(mi).ev;
    dat = MV(mi).hga;

    if numel(unique(ev.isFace)) < 2
        continue    % a bootstrap resample can lose a condition entirely
    end

    EEG = makeEEG();
    EEG.data   = dat;
    EEG.srate  = fs;
    EEG.nbchan = size(dat,1);
    EEG.pnts   = size(dat,2);
    EEG.trials = 1;
    EEG.xmin   = 0;
    EEG.xmax   = (EEG.pnts-1)/fs;
    EEG.times  = (0:EEG.pnts-1)/fs*1000;
    EEG.chanlocs = struct('labels', channels(:)');

    % ---- build the event list: fixations, plus cuts and saccades ---------
    % Unfold reads EEG.event and matches each entry's .type against the
    % eventtypes in cfgDesign. Every event of every type needs every field
    % the design references, so cut and saccade rows carry NaN for the
    % fixation-only predictors.
    nEv = numel(ev.lat);
    evs = struct('latency', num2cell(ev.lat(:).'), ...
                 'type',    repmat({'fixation'}, 1, nEv), ...
                 'urevent', num2cell(1:nEv));
    for e = 1:nEv
        evs(e).isFace = double(ev.isFace(e));
        evs(e).isiPre = ev.isiPre(e);
        if usePrevIsFace
            evs(e).prevIsFace = double(ev.prevIsFace(e));
        end
    end

    cutLat = MV(mi).cutLat;
    sacLat = MV(mi).sacLat;
    nCut = numel(cutLat); nSac = numel(sacLat);

    if nCut > 0
        ce = struct('latency', num2cell(cutLat(:).'), ...
                    'type',    repmat({'cut'}, 1, nCut), ...
                    'urevent', num2cell(nEv + (1:nCut)));
        [ce.isFace] = deal(NaN);
        [ce.isiPre] = deal(NaN);
        if usePrevIsFace, [ce.prevIsFace] = deal(NaN); end
        evs = [evs, ce];
    end
    if nSac > 0
        se = struct('latency', num2cell(sacLat(:).'), ...
                    'type',    repmat({'saccade'}, 1, nSac), ...
                    'urevent', num2cell(nEv + nCut + (1:nSac)));
        [se.isFace] = deal(NaN);
        [se.isiPre] = deal(NaN);
        if usePrevIsFace, [se.prevIsFace] = deal(NaN); end
        evs = [evs, se];
    end

    % Unfold expects events ordered by latency.
    [~, ordE] = sort([evs.latency]);
    evs = evs(ordE);
    for e = 1:numel(evs), evs(e).urevent = e; end

    EEG.event = evs; EEG.urevent = evs;

    % Unfold's default_spline asserts at least 4 splines, so df<4 is not a
    % valid request. Fail loudly rather than silently dropping the spline:
    % silently changing the model would make two runs incomparable.
    if ~isempty(isiSplineDf)
        assert(isiSplineDf >= 4, ...
            ['isiSplineDf must be >= 4 (Unfold requires at least 4 splines) ' ...
             'or [] to disable the spline. Got %d.'], isiSplineDf);
    end
    useSpline = ~isempty(isiSplineDf) && nEv > 4*isiSplineDf;
    if ~isempty(isiSplineDf) && ~useSpline && ~quiet
        warning(['Only %d events, need > %d for a df=%d spline. ' ...
                 'Falling back to no spline for movie %d.'], ...
            nEv, 4*isiSplineDf, isiSplineDf, MV(mi).movieNum);
    end

    % prevIsFace needs both levels present or the column is constant and the
    % design becomes singular. A bootstrap resample can lose one level.
    usePrev = usePrevIsFace && numel(unique(ev.prevIsFace)) > 1;
    if usePrevIsFace && ~usePrev && ~quiet
        warning('prevIsFace is constant for movie %d; dropping that term.', ...
            MV(mi).movieNum);
    end

    % isFace is coded 0/1, so a plain continuous term gives exactly the
    % face-minus-nonface difference and avoids any ambiguity about how
    % cat() picks its reference level and names the resulting column.
    % If you switch to cat(isFace), check ufr.param.name: the column will be
    % named for the non-reference LEVEL, and the sign follows from that.
    terms = {'1', 'isFace'};
    if usePrev,   terms{end+1} = 'prevIsFace'; end
    if useSpline, terms{end+1} = sprintf('spl(isiPre,%d)', isiSplineDf); end
    formula = ['y ~ ' strjoin(terms, ' + ')];

    % Multiple event types: eventtypes and formula are parallel cell arrays,
    % one formula per event type. The cut and saccade kernels are intercept
    % only -- their job is to absorb their own evoked response so it cannot
    % leak into the fixation kernel, not to be interpreted themselves.
    etypes = {{'fixation'}};
    forms  = {formula};
    if nCut > 0
        etypes{end+1} = {'cut'};
        forms{end+1}  = 'y ~ 1';
    end
    if nSac > 0
        etypes{end+1} = {'saccade'};
        forms{end+1}  = 'y ~ 1';
    end
    cfgDesign = struct('eventtypes', {etypes}, 'formula', {forms});
    if ~quiet
        fprintf('  movie %d: fixation %s', MV(mi).movieNum, formula);
        if nCut > 0, fprintf(' | cut y~1 (n=%d)', nCut); end
        if nSac > 0, fprintf(' | saccade y~1 (n=%d)', nSac); end
        fprintf('\n');
    end

    EEG = uf_designmat(EEG, cfgDesign);
    EEG = uf_timeexpandDesignmat(EEG, struct('timelimits', ufWin));
    EEG = uf_glmfit(EEG);
    EEG = ridgeGlmfit(EEG, ridgeLambda, quiet);
    ufr = uf_condense(EEG);

    if isempty(rerpT), rerpT = ufr.times(:)'; end

    % Locate the isFace predictor. ufr.param is a struct array; .name entries
    % are usually char but can be non-char (empty or nested) for spline
    % params, so string() on the whole cell fails. Walk it element by element.
    np = numel(ufr.param);
    pn = cell(1, np);
    for q = 1:np
        v = ufr.param(q).name;
        if iscell(v), if isempty(v), v = ''; else, v = v{1}; end, end
        if isstring(v), v = char(v); end
        if ~ischar(v), v = ''; end
        pn{q} = lower(v);
    end
    if ~quiet
        fprintf('  predictors: %s\n', strjoin(pn, ', '));
    end

    % With multiple event types every kernel has an intercept, so the
    % predictor list now contains several. Pull the EVENT each predictor
    % belongs to and match on both name and event, or the fixation intercept
    % could be confused with the cut intercept.
    pe = repmat({''}, 1, np);
    for q = 1:np
        if isfield(ufr.param, 'event')
            v = ufr.param(q).event;
            if iscell(v), if isempty(v), v = ''; else, v = v{1}; end, end
            if isstring(v), v = char(v); end
            if ~ischar(v), v = ''; end
            pe{q} = lower(v);
        end
    end
    if ~quiet && any(~cellfun(@isempty, pe))
        fprintf('  events    : %s\n', strjoin(pe, ', '));
    end

    % Match predictor names EXACTLY. contains(pn,'isface') would also match
    % 'previsface', and which one find(...,1) returned would then depend on
    % Unfold's column ordering. Exact match removes that dependence.
    isFix = cellfun(@isempty, pe) | strcmp(pe, 'fixation');
    iFace = find(strcmp(pn, 'isface') & isFix, 1);
    iPrev = find(strcmp(pn, 'previsface') & isFix, 1);
    iInt  = find(contains(pn, 'intercept') & isFix, 1);
    iCut  = find(contains(pn, 'intercept') & strcmp(pe, 'cut'), 1);
    if isempty(iFace)
        error(['Could not find the isFace predictor on the fixation event. ' ...
               'uf_condense returned predictors: %s (events: %s)'], ...
               strjoin(pn, ', '), strjoin(pe, ', '));
    end
    if isempty(iInt), iInt = 1; end

    % ufr.beta is chan x time x predictor. Unfold dropped one spline basis
    % for collinearity (the "removed due to collinearity (as intended)"
    % message), so verify the predictor index is actually addressable rather
    % than trusting numel(param) to match size(beta,3).
    nBetaPred = size(ufr.beta, 3);
    assert(iFace <= nBetaPred, ...
        ['isFace is predictor %d but uf_condense returned only %d beta ' ...
         'slices. Predictors: %s'], iFace, nBetaPred, strjoin(pn, ', '));

    bF = squeeze(ufr.beta(:,:,iFace));       % chan x time
    bI = squeeze(ufr.beta(:,:,min(iInt, nBetaPred)));
    if ~isempty(iPrev) && iPrev <= nBetaPred
        bP = squeeze(ufr.beta(:,:,iPrev));
    else
        bP = nan(size(bF));
    end
    % The cut kernel, kept for inspection: it shows WHAT the model absorbed.
    % A large cut kernel with a flat isFace kernel means the confound was
    % real and has been removed.
    if ~isempty(iCut) && iCut <= nBetaPred
        bC = squeeze(ufr.beta(:,:,iCut));
    else
        bC = nan(size(bF));
    end

    w = min(sum(ev.isFace), sum(~ev.isFace));   % weight by the SMALLER cell
    if isempty(accFace)
        accFace = w*bF; accInt = w*bI; accPrev = w*bP; accCut = w*bC;
    else
        L = min([size(accFace,2), size(bF,2)]);
        accFace = accFace(:,1:L) + w*bF(:,1:L);
        accInt  = accInt(:,1:L)  + w*bI(:,1:L);
        accPrev = accPrev(:,1:L) + w*bP(:,1:L);
        accCut  = accCut(:,1:L)  + w*bC(:,1:L);
        rerpT   = rerpT(1:L);
    end
    wsum = wsum + w;
end

assert(wsum > 0, 'No movie produced a usable fit.');
betaFace = accFace / wsum;
betaInt  = accInt  / wsum;
betaPrev = accPrev / wsum;
betaCut  = accCut  / wsum;
end

% -------------------------------------------------------------------------
function EEG = ridgeGlmfit(EEG, lambdaMult, quiet)
% COPIED from unfold_saccade_theta.m, with a quiet flag added so the
% bootstrap does not print thousands of lines. Keep the two in sync.
if nargin < 3, quiet = false; end
X = EEG.unfold.Xdc;
Y = EEG.data.';
P = size(X,2);

betaRef = EEG.unfold.beta_dc;
szRef   = size(betaRef);
nChan   = szRef(1);
if numel(szRef) < 3, szRef(3) = 1; end
nBasis  = szRef(2);
nPred   = szRef(3);
assert(nBasis*nPred == P, ...
    'ridgeGlmfit: P (%d) ~= nBasis*nPred (%d*%d).', P, nBasis, nPred);

XtX = full(X.' * X);
XtY = X.' * Y;

penalize = true(P,1);
try
    cn = EEG.unfold.colnames;
    isInt = contains(lower(cn), 'intercept');
    penalize(isInt) = false;
catch
end

lam = lambdaMult * mean(diag(XtX));
A   = XtX + lam * diag(double(penalize));
[Rc,pchol] = chol(A);
if pchol == 0
    betaFlat = Rc \ (Rc.' \ XtY);
else
    betaFlat = A \ XtY;
end
betaFlat = betaFlat.';

betaRidge = reshape(betaFlat, nChan, nBasis, nPred);
assert(isequal(size(betaRidge), size(betaRef)), ...
    'ridgeGlmfit: reshaped ridge beta shape ~= uf_glmfit beta shape.');

epsChk = 1e-6 * mean(diag(XtX));
beta0  = reshape(((XtX + epsChk*eye(P)) \ XtY).', nChan, nBasis, nPred);
denom  = max(abs(betaRef(:)));
if denom > 0
    relErr = max(abs(beta0(:) - betaRef(:))) / denom;
    if relErr > 5e-2
        error(['ridgeGlmfit: reshaped solve disagrees with uf_glmfit ' ...
               '(rel err %.2g) -> beta_dc reshape ordering is wrong.'], relErr);
    elseif ~quiet
        fprintf('    [ridge] ordering check OK (rel err %.1e), lambda=%.3g\n', relErr, lam);
    end
end

EEG.unfold.beta_dc = betaRidge;
EEG.unfold.channel = 1:nChan;
end

% -------------------------------------------------------------------------
function EEG = makeEEG()
% COPIED from unfold_saccade_theta.m. Unfold bundles only a PARTIAL EEGLAB
% (eeg_emptyset exists, eeg_checkset does not), so the struct is built here.
EEG = struct('setname','unfold', 'filename','', 'filepath','', ...
    'srate',[], 'data',[], 'nbchan',0, 'pnts',0, 'trials',1, ...
    'xmin',0, 'xmax',0, 'times',[], 'chanlocs',struct('labels',{}), ...
    'event',struct('latency',{},'type',{}), 'urevent',struct('latency',{},'type',{}), ...
    'icawinv',[], 'icaweights',[], 'icasphere',[], 'icaact',[], ...
    'epoch',[], 'reject',struct(), 'stats',struct(), 'etc',struct());
end
