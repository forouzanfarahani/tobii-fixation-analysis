%% Unfold: decompose the scene-cut cascade into cut, saccade, and fixation
%
%  THE QUESTION
%  A scene cut sets off a cascade: the cut itself is a visual transient, it
%  triggers a saccade ~300 ms later, and that saccade lands in a fixation
%  ~58 ms after that. All three contribute to the recorded signal, overlapping
%  in time.
%
%  This script estimates a separate kernel for each, then splits the kernels
%  by whether the fixation landed on a face. That answers a different question
%  from every previous version:
%
%    previous : "does the FIXATION response differ by face, once the cut
%                contribution is removed?"  (cut = nuisance)
%    this one : "of the response evoked by a scene cut, how much comes from
%                the cut, the saccade, and the fixation, and do those
%                components differ for face vs non-face scenes?"
%
%  HOW THE DECOMPOSITION WORKS
%  Nothing is epoched. Each event type gets its own time-expanded kernel on
%  the continuous signal, all estimated jointly:
%
%      cut      : y ~ 1 [+ isFace]    kernel time measured from the CUT
%      saccade  : y ~ 1 [+ isFace]    kernel time measured from SACCADE ONSET
%      fixation : y ~ 1 + isFace ...  kernel time measured from FIXATION ONSET
%
%  Each kernel has its own t=0. They are separable because the intervals
%  between the three events VARY from trial to trial. If every cut were
%  followed by a saccade at exactly 300 ms the design would be singular; the
%  measured spread (median ~300 ms, tail to ~1 s) is what makes it work.
%
%  WHERE THE FACE SPLIT GOES
%  splitCutByFace     : does the CUT response differ by scene content, BEFORE
%                       the eyes arrive? This is the novel comparison and
%                       arguably the most interesting one.
%  splitSaccadeByFace : does the saccade response differ?
%  splitFixationByFace: the familiar question, kept for comparability.
%
%  ############ THE COLLINEARITY RISK ############
%  Saccade and fixation are separated by a nearly constant ~58 ms, so their
%  kernels are strongly collinear. Adding both may destabilise the fit. The
%  ridge ordering check is the guard: if relative error climbs above ~1e-2,
%  distrust the split. Run with modelSaccade = false first to see the
%  two-kernel baseline, then turn it on and check what changed.
%  ###############################################
%
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  selectContactsByAnatomy, matchRerefLabels.
%  Requires: Unfold toolbox on the path.
% -------------------------------------------------------------------------
% ---- batch hook -----------------------------------------------------------
% A driver (batch_cascade_face.m) may pre-set a BATCH struct before calling
% this script. When BATCH exists the workspace is NOT cleared, so the driver's
% loop state survives, and the settings below are overridden further down.
% Run interactively (no BATCH in scope) and behaviour is exactly as before.
if ~exist('BATCH','var')
    clear; clc; close all;
else
    clc; close all;
end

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
movies      = [1 2 3];                % live-action only. Movies 4 and 5 are
                                      % cartoons: see the project doc section
                                      % 'Movies 4+5 alone: the cartoon fit'.
                                      % Pooling them weakens betaFace where the
                                      % effect exists and costs 3.4x the runtime.
referencing = 'bipolar';     %  'monopolar' | 'median' (CMR) | 'bipolar' | 'laplacian'
wmRefMap    = {};          % {shank, WMcontact}; auto-built from coordFile if left empty
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT','FUS'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';

% --- Unfold design --------------------------------------------------------
ufWin        = [-0.3 0.9];        % deconvolution window (s)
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

% --- the three kernels ----------------------------------------------------
modelCut     = true;    % kernel for the scene cut itself, t=0 at the cut
modelSaccade = false;   % kernel for the saccade, t=0 at saccade onset.
                        % OFF by default: a saccade is followed by its
                        % fixation at a nearly constant ~58 ms, so the two
                        % kernels are strongly collinear. Turn on only after
                        % seeing the two-kernel baseline, and check the ridge
                        % ordering check afterwards.
                        % (fixation is always modelled)

% --- how the movies are combined ------------------------------------------
concatMovies = true;    % TRUE  = splice movies 1..N into one continuous
                        %         recording, shift every latency by that
                        %         movie's offset, and fit the design ONCE.
                        % FALSE = legacy: fit each movie separately and
                        %         average the betas weighted by trial count.
                        %
                        % WHY THIS MATTERS. Under the legacy per-movie fit
                        % every cell of every factor has to be populated
                        % WITHIN a movie. That is fine for the two-level
                        % isFace contrast but caps everything richer: a
                        % 4-level fixType (face-after-face, face-after-non,
                        % ...) has 214 face-after-face events in NY961 when
                        % pooled, but only 167/28/19 per movie, and across the
                        % 24-subject cohort the smallest per-movie cell runs
                        % 0-16 -- two subjects have an EMPTY cell, so the term
                        % goes constant and is silently dropped. Concatenating
                        % makes the pooled cells the ones that are fitted.
                        %
                        % WHAT IT COSTS. One design matrix instead of three,
                        % so XtX is the same width but built from ~3x the
                        % samples: the Cholesky cost is unchanged, the X'X
                        % accumulation roughly triples. Set FALSE to reproduce
                        % any result produced before 2026-08.
movieIntercept = true;  % add per-movie dummy predictors to the FIXATION
                        % kernel when concatenating (movie 1 = reference).
                        %
                        % WHY. Movies differ in baseline HGA and in mean
                        % fixation response. Without a movie term those
                        % differences land in the common intercept, and since
                        % the face PROPORTION also differs by movie (NY961:
                        % 27%, 21%, 25%) that leaks into betaFace. With the
                        % dummies the face contrast is adjusted for movie --
                        % the same protection the per-movie fit gave, but now
                        % with pooled statistical power.
                        %
                        % NOTE this assumes the face effect is ADDITIVE across
                        % movies (no movie x isFace interaction). That is the
                        % same assumption the weighted average made.
                        % Nuisance kernels (cut, saccade) keep a single
                        % intercept: splitting them by movie would rebuild the
                        % per-movie problem for no scientific gain.
seamGapSec = [];        % zero-padding inserted between spliced movies, in s.
                        % [] = max(abs(ufWin)) + 0.1, which guarantees no
                        % event's deconvolution window can reach across a
                        % seam into the neighbouring movie. Gap samples get an
                        % all-zero design row, so they contribute nothing to
                        % X'X or X'Y.

% --- where the face split goes --------------------------------------------
% Each kernel can carry its own isFace term. Which ones you enable decides
% what the comparison means.
splitCutByFace      = false;   % does the CUT response differ by whether the
                              % scene the eyes are about to land on contains
                              % a face? This is answered BEFORE the eyes
                              % arrive, so it is about scene content rather
                              % than foveation. The novel comparison.
splitSaccadeByFace  = false;   % does the saccade response differ? Only used
                              % when modelSaccade is true.
splitFixationByFace = true;   % the familiar question: does the fixation
                              % response differ by what was foveated.

% Only cuts that actually trigger an eye movement can be labelled face or
% non-face, since the label comes from where the eyes land. Cuts with no
% qualifying saccade+fixation get isFace = NaN and contribute to the cut
% intercept but not to the cut face-split.
maxCutToSac  = 1.00;    % s. Longest cut-to-saccade interval still counted as
                        % a response to that cut.
minCutToSac  = 0.08;    % s. Saccades sooner than this were programmed before
                        % the cut.
maxSacToFix  = 0.20;    % s. Longest saccade-to-fixation gap accepted as that
                        % saccade's landing fixation.

splitCutByScene = false;  % model scene changes and continuity cuts as TWO
                         % separate cut kernels instead of one.
                         %
                         % WHY. A scene change is a bigger perceptual reset
                         % than a continuity cut within an ongoing scene. One
                         % kernel fits the AVERAGE of two different responses,
                         % and a misspecified nuisance regressor leaves
                         % residual variance that can end up in the fixation
                         % kernel.
                         %
                         % Unlike splitCutByFace, this label belongs to the
                         % CUT itself: it is known independently of where the
                         % eyes went, and EVERY cut has one. So it costs no
                         % trials and shares no variance with the fixation
                         % isFace term.
                         % NY961 movies 1-3: 37 scene changes, 88 continuity
                         % (125 cuts kept of 129 with start_time > 0).
cutTypes     = {'cut','zoom in','zoom out'};
                        % {} = all. NOTE: a zoom is not an instantaneous
                        % onset the way a hard cut is, so pooling them under
                        % one kernel assumes a shape they may not share.
                        % Use {'cut'} if you want the clean version.

usePrevIsFace = false;            % add prevIsFace as a predictor.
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

targetFs    = 512;      % downsample the EDF to this rate after notching.
                        % [] = keep the native rate.
                        %
                        % WHY. The triggers are in 2048 Hz samples, so we
                        % open the full-rate EDF and decimate in code rather
                        % than opening the 512 Hz copy on the drive -- that
                        % keeps one clock throughout. The notch runs first,
                        % at 2048, where 60/120/180 Hz are well resolved.
                        %
                        % WHAT IT BUYS. ufWin=[-0.3 0.9] gives nBasis 2457 at
                        % 2048 Hz and 615 at 512, so with ~11 predictors the
                        % design goes P=27027 -> 6765. ridgeGlmfit forms a
                        % DENSE P x P XtX: 5.8 GB -> 366 MB, and one Cholesky
                        % gets ~64x cheaper. That is what makes nBoot=400
                        % and parfor possible at all -- at 2048 a single
                        % bootstrap worker needs >7 GB.
                        %
                        % WHAT IT COSTS. Nyquist drops to 256 Hz, so the
                        % 70-150 Hz band still fits with headroom, but 150 Hz
                        % now sits at 0.59 of Nyquist instead of 0.15. Verify
                        % once against a native-rate fit before trusting it.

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
nBoot       = 100;                  % 0 = skip (recommended for the first run)

% Parallel bootstrap. Sized by MEMORY, not by cores: each worker holds its own
% dense P x P XtX plus a copy of MV, which at 512 Hz is roughly 0.4 GB + 0.1 GB,
% so 6 workers sit near 3 GB of the ~22 GB MATLAB reports as available here.
% The default profile opens 24 workers, which would not fit, so the pool is
% always opened or resized explicitly. Set to 1 to force serial; it is ignored
% with a warning when fs > 1024, where a single fit needs ~12 GB on its own.
bootWorkers = 6;

% Keep the raw per-iteration bootstrap array, not just the 2.5/97.5 bands.
% WHY. Percentile bands cannot be re-derived into anything else. Every
% sensitivity analysis we actually care about -- subtracting each iteration's
% own pre-window mean, a cluster-mass statistic instead of peak-picking, a
% different CI level, pooling contacts within a shank -- needs the full
% nBoot x nCh x nT array. Without it each of those costs another full run.
% COST. single precision, 512 Hz, ufWin=[-0.3 0.9] -> nT=615:
%   400 x 28ch x 615 x 4 B = 28 MB per kernel, ~83 MB per subject for all
%   three, ~400 MB for the 8-subject batch. Cheap insurance.
saveBootRaw = true;

% ---- batch overrides ------------------------------------------------------
% Applied AFTER every default above so a driver always wins. Only the fields
% actually present in BATCH are touched; everything else keeps its default.
if exist('BATCH','var') && isstruct(BATCH)
    if isfield(BATCH,'subID'),       subID       = BATCH.subID;       end
    if isfield(BATCH,'block'),       block       = BATCH.block;       end
    if isfield(BATCH,'movies'),      movies      = BATCH.movies;      end
    if isfield(BATCH,'referencing'), referencing = BATCH.referencing; end
    if isfield(BATCH,'nBoot'),       nBoot       = BATCH.nBoot;       end
    if isfield(BATCH,'bootWorkers'), bootWorkers = BATCH.bootWorkers; end
    if isfield(BATCH,'saveBootRaw'), saveBootRaw = BATCH.saveBootRaw; end
    if isfield(BATCH,'anatTargets'), anatTargets = BATCH.anatTargets; end
    if isfield(BATCH,'ridgeLambda'), ridgeLambda = BATCH.ridgeLambda; end
    if isfield(BATCH,'isiSplineDf'), isiSplineDf = BATCH.isiSplineDf; end
    % These two change the DESIGN, so they also change the output filename
    % (_prev, _scene). They were missing from this list until 2026-08-04:
    % setting BATCH.usePrevIsFace was silently ignored, which meant the run
    % had the SAME config and therefore the SAME stem as the previous batch
    % and would have overwritten it. Same failure mode as movieIntercept.
    if isfield(BATCH,'usePrevIsFace'),  usePrevIsFace  = BATCH.usePrevIsFace;  end
    if isfield(BATCH,'splitCutByScene'),splitCutByScene= BATCH.splitCutByScene;end
    fprintf('[batch] %s block %d movies [%s] ref %s nBoot %d\n', ...
            subID, block, strjoin(string(movies),' '), referencing, nBoot);
end

assert(~isempty(which('uf_designmat')), ...
    'Unfold toolbox not on the path. addpath(genpath(<unfold dir>)) first.');

if ~exist(outDir,'dir'), mkdir(outDir); end

%% ==========================================================================
%  Per-movie: load, HGA, fixation events
%  =========================================================================
taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
%taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block1-ECoG', subID));
coordFile = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

MV = struct('movieNum',{},'hga',{},'ev',{},'cutLat',{},'cutIsF',{},'cutCat',{}, ...
            'sacLat',{},'sacIsF',{}, ...
            'fs',{},'channels',{},'anatT',{},'srcLab',{});

for mi = 1:numel(movies)
    movieNum = movies(mi);
    fprintf('\n===== movie %d =====\n', movieNum);

    [startSec, endSec, mInfo] = loadMovieWindow(timesDir, subID, block, movieNum);
    fprintf('window [%.1f, %.1f] s (%.1f s)\n', startSec, endSec, mInfo.durationSec);

    % Naming is not uniform across subjects -- some folders hold
    % <sub>_FilmFest_Block2.EDF, others a single <sub>_FilmFest_BLOCK1&2.edf
    % spanning two blocks, and most hold a decimated copy alongside the
    % full-rate file. resolveEdfPath reads subjects.csv when there is a row
    % for this subject/block and otherwise parses the block token out of
    % every *.edf in the folder; it errors on ambiguity instead of taking
    % whichever file the OS listed first.
    if mi == 1
        edfPath = resolveEdfPath(subID, block, 'TaskDir', taskDir);
    end

    % PadSec must cover the deconvolution reach so events near the movie edge
    % still have modelled support.
    padSec = max(1, max(abs(ufWin)) + 0.5);
    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', padSec, ...
                     'ApplyNotch', applyNotch, 'TargetFs', targetFs);
    fs = D.fs;

    % SAMPLE-RATE GUARD. Compare the trigger file's implied rate against the
    % EDF's NATIVE rate, not the post-downsample rate -- a mismatch here
    % means we opened the decimated copy instead of the file the triggers
    % were built from, which is a different problem from decimating on
    % purpose. Windowing is in seconds and survives either way, but the HGA
    % band and every downstream latency do not.
    fsNative = D.fsNative;
    if isfield(mInfo,'fs') && ~isempty(mInfo.fs) && abs(mInfo.fs - fsNative) > 1
        warning('unfold_cascade_face:fsMismatch', ...
            ['EDF native sample rate is %g Hz but the trigger file implies ' ...
             '%g Hz. Check that\n    %s\nis the recording the triggers ' ...
             'were made from.'], fsNative, mInfo.fs, edfPath);
    end
    assert(max(hgaFreqs) < 0.45*fs, ...
        ['HGA band reaches %g Hz but fs is %g Hz (Nyquist %g). Either this ' ...
         'is the wrong EDF or hgaFreqs needs lowering.'], ...
        max(hgaFreqs), fs, fs/2);
    if strcmpi(referencing,'wmref') && isempty(wmRefMap)
        wmRefMap = buildWmRefMap(coordFile, 'Labels', D.labels);
    end
    [data, labels] = ieeg_reref(D.data, D.labels, referencing, wmRefMap);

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
    if requireInMovie
        assert(ismember('in_movie', F.Properties.VariableNames), ...
            'requireInMovie is set but %s has no in_movie column.', facePath);
        keepF = keepF & logical(F.in_movie);
        % Also drop fixations off the movie image (letterbox bars / off-screen);
        % present only in _face.csv from the current categorizeFixationsFace.
        if ismember('in_movie_area', F.Properties.VariableNames)
            keepF = keepF & logical(F.in_movie_area);
        end
    end

    tStartUs = double(F.start_tobii_us);
    onsetTobiiUs = median(tStartUs - F.onset_s*1e6);
    edfSec = tobiiToEDF(tStartUs, startSec, onsetTobiiUs, fs);

    % PREVIOUS fixation's label, computed on the FULL sorted list BEFORE any
    % filtering. Taking it after filtering would give the previous SURVIVING
    % fixation, which can be several fixations back; the brain responded to
    % whatever actually preceded, whether or not we analyze that trial.
    prevIsFace = [false; onFace(1:end-1)];
    sacDx = [NaN; diff(double(F.x))];   % incoming saccade horizontal component (F is time-sorted); sign=left/right
    sacDy = [NaN; diff(double(F.y))]; sacAmp = hypot(sacDx, sacDy);   % incoming saccade amplitude (px)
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
    sacL = double(sacDx(keepF) < 0);    % 1 leftward incoming saccade, 0 rightward (first fixation -> 0)
    sacA = sacAmp(keepF);               % incoming saccade amplitude per kept fixation

    % isiPre on the KEPT events, in seconds
    [lat, so] = sort(lat(:)); isFc = isFc(so); pFc = pFc(so); sacL = sacL(so); sacA = sacA(so);
    isiPre = [NaN; diff(lat)]/fs;
    isiPre(isnan(isiPre)) = median(isiPre, 'omitnan');
    sacA(isnan(sacA)) = median(sacA, 'omitnan');   % first fixation has no incoming saccade

    fprintf('fixations: %d on-face, %d non-face (prev-face: %d)\n', ...
        sum(isFc), sum(~isFc), sum(pFc));

    % ---- THE CASCADE: cut -> saccade -> fixation --------------------------
    % Each cut is linked to the saccade it triggers and the fixation that
    % saccade lands in. That chain is what lets the face label (which comes
    % from the LANDING fixation) propagate back onto the cut and saccade
    % events, so all three kernels can be split by face.
    %
    % Saccades are always loaded, even when modelSaccade is false, because
    % the chain needs them to find the landing fixation.
    fixFile = fullfile(fixDir, [faceStem '_fix.mat']);
    assert(exist(fixFile,'file')==2, '_fix.mat not found: %s', fixFile);
    Sfx = load(fixFile);
    assert(isfield(Sfx,'events'), 'no events table in %s', fixFile);
    evTy   = string(Sfx.events.type);
    sacUs  = sort(double(Sfx.events.start_tobii_us(evTy == "saccade")));
    sacSecAll = tobiiToEDF(sacUs, startSec, onsetTobiiUs, fs);
    sacTmov   = sacSecAll - startSec;          % seconds from movie onset

    % fixation times in movie seconds, aligned with the kept-fixation list
    fixTmov = double(F.onset_s);

    cutLat = []; cutIsF = []; cutCat = {}; sacLat = []; sacIsF = [];
    nChain = 0; nNoSac = 0; nNoFix = 0;

    if modelCut
        cutFile = fullfile(cutDir, sprintf('updated_block_%d_movie_%d.csv', ...
            block, movieNum));
        assert(exist(cutFile,'file')==2, 'cut file not found: %s', cutFile);
        Ct   = readtable(cutFile);
        cutT = double(Ct.start_time);
        if ~isempty(cutTypes)
            ctype = lower(strtrim(getCol(Ct,'cut_type')));
            keepC = ismember(ctype, lower(cutTypes));
        else
            keepC = true(numel(cutT),1);
        end
        keepC = keepC & cutT > 0;      % start_time 0 is movie onset, not a cut
        % scene_category travels with the cut times through the sort, so the
        % two stay aligned. Every cut has a category, unlike the face label.
        scat  = lower(strtrim(getCol(Ct,'scene_category')));
        [cutT, cOrd] = sort(cutT(keepC));
        cutCatAll = scat(keepC);
        cutCatAll = cutCatAll(cOrd);

        cutIsFace = nan(numel(cutT),1);      % face label of the landing fixation
        sacPick   = nan(numel(cutT),1);      % movie-seconds of the chosen saccade
        for c = 1:numel(cutT)
            ct = cutT(c);
            k = find(sacTmov >= ct + minCutToSac & sacTmov <= ct + maxCutToSac, 1, 'first');
            if isempty(k), nNoSac = nNoSac + 1; continue; end
            st = sacTmov(k);
            q = find(keepF & fixTmov > st, 1, 'first');
            if isempty(q), nNoFix = nNoFix + 1; continue; end
            if fixTmov(q) - st > maxSacToFix, nNoFix = nNoFix + 1; continue; end
            if any(sacTmov > st & sacTmov < fixTmov(q)), nNoFix = nNoFix + 1; continue; end
            cutIsFace(c) = double(onFace(q));
            sacPick(c)   = st;
            nChain = nChain + 1;
        end

        cutIdx = round((startSec + cutT - tOffsetSec) * fs) + 1;
        ok = cutIdx >= 1 & cutIdx <= size(HGA,2);
        cutLat = cutIdx(ok);
        cutIsF = cutIsFace(ok);
        cutCat = cutCatAll(ok);
        % Unfold cannot take NaN in the design matrix, so cuts with no linked
        % saccade+fixation cannot be kept when the cut kernel is face-split.
        if splitCutByFace
            hasLbl = ~isnan(cutIsF);
            if any(~hasLbl)
                fprintf('  dropping %d unlinked cuts (no face label)\n', sum(~hasLbl));
            end
            cutLat = cutLat(hasLbl);
            cutIsF = cutIsF(hasLbl);
            cutCat = cutCat(hasLbl);
        end

        if modelSaccade
            sp = sacPick(ok);
            good = ~isnan(sp);
            sIdx = round((startSec + sp(good) - tOffsetSec) * fs) + 1;
            inR  = sIdx >= 1 & sIdx <= size(HGA,2);
            sacLat = sIdx(inR);
            sf = cutIsF(good);
            sacIsF = sf(inR);
        end

        fprintf(['cuts: %d modelled (%d linked to a saccade+fixation: ' ...
                 '%d face, %d non-face; no saccade %d, no landing fixation %d)\n'], ...
            numel(cutLat), nChain, sum(cutIsF==1), sum(cutIsF==0), nNoSac, nNoFix);
        if splitCutByScene
            fprintf('  cut kernels: %d scene change, %d continuity\n', ...
                sum(strcmp(cutCat,'scene change')), ...
                sum(strcmp(cutCat,'continuity cut')));
        end
        if modelSaccade
            fprintf('saccades: %d modelled (cut-triggered only)\n', numel(sacLat));
        end
    end

    % ---- identifiability check -------------------------------------------
    % Deconvolution separates two event types by their DIFFERENT temporal
    % distributions relative to each other. It needs two things:
    %
    %   1. many fixations that are NOT near a cut, to anchor the fixation
    %      kernel independently of the cut kernel
    %   2. VARIABILITY in the cut-to-fixation interval among those that are
    %
    % Point 2 matters as much as point 1 and is easy to miss. If every cut
    % were followed by a fixation at exactly 300 ms, the two regressors would
    % be a fixed shift apart and the design singular no matter how many
    % events there are. The measured spread (median ~300 ms, tail to ~1 s) is
    % what makes this work.
    %
    % NOTE: this is a DIAGNOSTIC ONLY. It removes no trials. Every fixation
    % enters the model regardless of what this reports, which is the whole
    % point of deconvolving rather than selecting trials. Changing
    % nearCutWin only changes the number printed.
    if modelCut && ~isempty(cutLat)
        win1 = round(1.0*fs);
        d2c  = nan(numel(lat),1);          % samples from the preceding cut
        for q = 1:numel(lat)
            dd = lat(q) - cutLat;
            dd = dd(dd >= 0);
            if ~isempty(dd), d2c(q) = min(dd); end
        end
        near = d2c <= win1;
        pct  = 100*sum(near)/max(numel(lat),1);
        fprintf('  %.0f%% of fixations fall within %.1f s after a cut\n', pct, win1/fs);
        if any(near)
            dn = sort(d2c(near))/fs;
            fprintf(['    of those: median %.0f ms, IQR %.0f-%.0f ms ' ...
                     '(spread is what makes the design identifiable)\n'], ...
                1000*dn(max(1,round(0.50*numel(dn)))), ...
                1000*dn(max(1,round(0.25*numel(dn)))), ...
                1000*dn(max(1,round(0.75*numel(dn)))));
        end
        if pct > 40
            warning(['%.0f%% of fixations follow a cut within %.1f s. Cut and ' ...
                     'fixation regressors are highly overlapped here. This does ' ...
                     'NOT drop trials, but watch the ridge ordering check, and ' ...
                     'consider a shorter ufWin (less kernel overlap) or a larger ' ...
                     'ridgeLambda.'], pct, win1/fs);
        end
    end

    MV(end+1) = struct('movieNum',movieNum,'hga',HGA, ...
        'ev',struct('lat',lat,'isFace',isFc,'prevIsFace',pFc,'isiPre',isiPre,'sacLeft',sacL,'sacAmp',sacA), ...
        'cutLat',cutLat,'cutIsF',cutIsF,'cutCat',{cutCat}, ...
        'sacLat',sacLat,'sacIsF',sacIsF, ...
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
if modelCut,     nPredApprox = nPredApprox + 1 + splitCutByFace + splitCutByScene; end
if modelSaccade, nPredApprox = nPredApprox + 1 + splitSaccadeByFace; end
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
[betaFace, betaInt, rerpT, betaPrev, betaCut, betaCutFace, betaSacFace, betaSacL] = ...
    fitUnfoldFace(MV, channels, fs, ufWin, ...
    ridgeLambda, isiSplineDf, usePrevIsFace, modelCut, modelSaccade, ...
    splitCutByFace, splitSaccadeByFace, splitFixationByFace, splitCutByScene, ...
    false, concatMovies, movieIntercept, seamGapSec);

%% Bootstrap CI (optional) --------------------------------------------------
% Resamples fixations, cuts AND saccades (with replacement, within movie) and
% refits, so every face kernel -- fixation, cut and saccade -- gets its own
% band, not just the fixation one.
bootBandFace = []; bootBandCut = []; bootBandSac = [];
if nBoot > 0
    fprintf('Bootstrapping (%d iterations)...\n', nBoot);
    nCh = numel(channels); nT = numel(rerpT);
    bootFace = nan(nBoot, nCh, nT);
    bootCut  = nan(nBoot, nCh, nT);
    bootSac  = nan(nBoot, nCh, nT);

    % --- pre-draw every resample index, in the serial order -----------------
    % parfor does not fix the order iterations execute in, so drawing from the
    % RNG inside the loop would make the answer depend on worker scheduling.
    % Everything is therefore drawn up front under a fixed seed, consuming the
    % stream in exactly the order the old serial loop did (iteration by
    % iteration, movie by movie, fixations then cuts then saccades). A parallel
    % run is then bit-identical to a serial one, and to every earlier serial run
    % with the same config. It also makes a checkpoint resume exact rather than
    % merely equivalent: iteration b uses IDX{b} whenever it is computed.
    rng(1);
    nMV = numel(MV);
    IDX = cell(nBoot,1);
    for b = 1:nBoot
        S = struct('pick',cell(1,nMV),'pc',cell(1,nMV),'ps',cell(1,nMV));
        for mi = 1:nMV
            nf = numel(MV(mi).ev.lat);
            S(mi).pick = randi(nf, nf, 1);
            nc = numel(MV(mi).cutLat);
            if nc > 0, S(mi).pc = randi(nc, nc, 1); else, S(mi).pc = zeros(0,1); end
            ns = numel(MV(mi).sacLat);
            if ns > 0, S(mi).ps = randi(ns, ns, 1); else, S(mi).ps = zeros(0,1); end
        end
        IDX{b} = S;
    end

    % --- parallel pool, sized by memory rather than by cores -----------------
    % Opened explicitly because the default profile on this machine starts 24
    % workers, which at ~0.5 GB each would exhaust the ~22 GB MATLAB reports.
    % An existing pool of the wrong size is closed rather than reused.
    nWork = 0;
    if bootWorkers > 1
        if fs > 1024
            warning('unfold_cascade_face:bootSerial', ...
                ['fs = %g Hz: one ridge fit alone needs ~12 GB here, so the ' ...
                 'bootstrap runs serially. Set targetFs = 512 to parallelise.'], fs);
        else
            try
                pool = gcp('nocreate');
                if ~isempty(pool) && pool.NumWorkers ~= bootWorkers
                    fprintf('  closing existing pool (%d workers) to resize to %d\n', ...
                            pool.NumWorkers, bootWorkers);
                    delete(pool); pool = [];
                end
                if isempty(pool), pool = parpool('Processes', bootWorkers); end
                nWork = pool.NumWorkers;
                fprintf('  parallel bootstrap on %d workers\n', nWork);
            catch ME
                warning('unfold_cascade_face:noPool', ...
                    'Could not start a parallel pool (%s); running serially.', ME.message);
                nWork = 0;
            end
        end
    end

    % --- crash-safe checkpointing -------------------------------------------
    % A 1000-iteration bootstrap is hours of compute held only in RAM; if the
    % MATLAB session dies, everything is lost (2026-07-28 incident: session
    % died mid-run, ~0 iterations recoverable). Checkpoint every ckptEvery
    % iterations and resume if a checkpoint for THIS exact config exists.
    % Delete outDir/_bootckpt_<sub>_b<blk>_<ref>.mat to force a fresh run.
    % The signature carries |v2 and the pre-concatenation back-compat clause is
    % gone: the draw scheme changed with the pre-drawn indices above, so a v1
    % checkpoint would be continued from a different random stream.
    ckptEvery = 25;
    ckptFile  = fullfile(outDir, sprintf('_bootckpt_%s_b%d_%s.mat', subID, block, referencing));
    ckptSig   = sprintf('%s|b%d|%s|nBoot%d|nCh%d|nT%d|win%g_%g|lam%g|df%d|p%d|f%d%d%d%d|cat%d%d|v3', ...
        subID, block, referencing, nBoot, nCh, nT, ufWin(1), ufWin(2), ridgeLambda, ...
        isiSplineDf, usePrevIsFace, splitCutByFace, splitSaccadeByFace, ...
        splitFixationByFace, splitCutByScene, concatMovies, movieIntercept);

    bStart = 1;
    if exist(ckptFile, 'file')
        C = load(ckptFile);
        if isfield(C,'sig') && strcmp(C.sig, ckptSig) && C.bDone < nBoot
            bootFace(1:C.bDone,:,:) = C.bootFace;
            bootCut (1:C.bDone,:,:) = C.bootCut;
            bootSac (1:C.bDone,:,:) = C.bootSac;
            bStart = C.bDone + 1;
            fprintf('  resuming from checkpoint: %d/%d already done (saved %s)\n', ...
                    C.bDone, nBoot, C.stamp);
        elseif isfield(C,'sig') && ~strcmp(C.sig, ckptSig)
            warning('unfold_cascade_face:ckptMismatch', ...
                'Checkpoint exists but is for a different configuration; starting fresh.');
        end
        C = [];
    end

    % --- the loop: serial over checkpoint chunks, parallel inside a chunk ----
    % parfor(...,0) degrades to an ordinary serial loop, so nWork = 0 needs no
    % separate code path. Chunking bounds how much is lost to a crash without
    % paying the checkpoint write on every iteration.
    tBoot = tic; nDone0 = bStart - 1;
    b = bStart;
    while b <= nBoot
        bEnd  = min(b + ckptEvery - 1, nBoot);
        chunk = b:bEnd;
        nThis = numel(chunk);
        idxC  = IDX(chunk);                 % sliced input: only this chunk ships
        cF = nan(nThis, nCh, nT);
        cC = nan(nThis, nCh, nT);
        cS = nan(nThis, nCh, nT);
        cErr = repmat({''}, nThis, 1);
        parfor (j = 1:nThis, nWork)
            % sliced outputs must be assigned on EVERY iteration, including the
            % failure path, so the fill happens into locals and is written back
            % unconditionally at the end of the body.
            tF = nan(1, nCh, nT); tC = nan(1, nCh, nT); tS = nan(1, nCh, nT);
            eMsg = '';
            try
                MVb = resampleMovies(MV, idxC{j});
                [bF,~,~,~,~,bCF,bSF] = fitUnfoldFace(MVb, channels, fs, ufWin, ridgeLambda, ...
                    isiSplineDf, usePrevIsFace, modelCut, modelSaccade, ...
                    splitCutByFace, splitSaccadeByFace, splitFixationByFace, ...
                    splitCutByScene, true, concatMovies, movieIntercept, seamGapSec);
                L = min(nT, size(bF,2));
                tF(1,:,1:L) = bF(:,1:L);
                if ~all(isnan(bCF(:))), tC(1,:,1:L) = bCF(:,1:L); end
                if ~all(isnan(bSF(:))), tS(1,:,1:L) = bSF(:,1:L); end
            catch ME
                % a resample can be degenerate (e.g. all one condition). The old
                % code swallowed this silently, which made a bootstrap that had
                % quietly dropped half its iterations look identical to one that
                % had not. Record the reason and report it.
                eMsg = ME.message;
            end
            cF(j,:,:) = tF; cC(j,:,:) = tC; cS(j,:,:) = tS; cErr{j} = eMsg;
        end
        bootFace(chunk,:,:) = cF;
        bootCut (chunk,:,:) = cC;
        bootSac (chunk,:,:) = cS;
        for j = 1:nThis
            if ~isempty(cErr{j})
                fprintf('  ! iteration %d failed: %s\n', chunk(j), cErr{j});
            end
        end
        cF = []; cC = []; cS = [];   % freed by reassignment, not CLEAR, which is
                                     % restricted in a scope containing a parfor

        ck = struct();
        ck.bDone    = bEnd;
        ck.sig      = ckptSig;
        ck.stamp    = datestr(now, 'yyyy-mm-dd HH:MM:SS');
        ck.bootFace = bootFace(1:bEnd,:,:);
        ck.bootCut  = bootCut(1:bEnd,:,:);
        ck.bootSac  = bootSac(1:bEnd,:,:);
        % write to a temp file and rename, so a crash mid-save cannot leave a
        % truncated checkpoint where a good one used to be
        tmpCkpt = [ckptFile '.tmp'];
        save(tmpCkpt, '-v7.3', '-nocompression', '-struct', 'ck');
        movefile(tmpCkpt, ckptFile, 'f');
        ck = [];                     % ~100 MB at nBoot=400

        rate = toc(tBoot)/max(1, bEnd - nDone0);
        fprintf('  %d/%d   %.1f s/iter   ~%.0f min left\n', ...
                bEnd, nBoot, rate, rate*(nBoot-bEnd)/60);
        b = bEnd + 1;
    end

    nBad = sum(all(all(isnan(bootFace),3),2));
    if nBad > 0
        warning('unfold_cascade_face:bootFailures', ...
            '%d of %d bootstrap iterations produced no fit; the bands are built from %d.', ...
            nBad, nBoot, nBoot-nBad);
    end
    bootBandFace = prctile(bootFace, [2.5 97.5], 1);       % 2 x chan x time
    if any(~isnan(bootCut(:))), bootBandCut = prctile(bootCut, [2.5 97.5], 1); end
    if any(~isnan(bootSac(:))), bootBandSac = prctile(bootSac, [2.5 97.5], 1); end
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

%% Figure: one row per kernel, one column per channel ----------------------
% Each kernel has its OWN t=0 (cut onset, saccade onset, fixation onset), so
% they cannot share a panel. Rows are the cascade stages.
rows = {}; ttl = {}; bands = {};
if splitCutByFace && any(~isnan(betaCutFace(:)))
    rows{end+1} = betaCutFace; ttl{end+1} = 'CUT kernel: face - non-face (t=0 at cut)'; bands{end+1} = bootBandCut;
end
if splitSaccadeByFace && any(~isnan(betaSacFace(:)))
    rows{end+1} = betaSacFace; ttl{end+1} = 'SACCADE kernel: face - non-face (t=0 at saccade onset)'; bands{end+1} = bootBandSac;
end
if splitFixationByFace
    rows{end+1} = betaFace; ttl{end+1} = 'FIXATION kernel: face - non-face (t=0 at fixation onset)'; bands{end+1} = bootBandFace;
end
if exist('betaSacL','var') && any(~isnan(betaSacL(:)))
    rows{end+1} = betaSacL; ttl{end+1} = 'FIXATION kernel: leftward - rightward incoming saccade'; bands{end+1} = [];
end
assert(~isempty(rows), 'No face-split kernel was estimated.');

nCh = numel(channels); nR = numel(rows);
figure('Color','w','Position',[40 40 min(300*nCh,1900) 300*nR]);
tl = tiledlayout(nR, nCh, 'TileSpacing','compact','Padding','compact');
for r = 1:nR
    for kc = 1:nCh
        ax = nexttile(tl); hold(ax,'on');
        bd = bands{r};
        if ~isempty(bd)
            lo = squeeze(bd(1,kc,:))'; hi = squeeze(bd(2,kc,:))';
            tt = rerpT(1:min(numel(rerpT),numel(lo)));
            fill(ax, [tt fliplr(tt)], [lo(1:numel(tt)) fliplr(hi(1:numel(tt)))], ...
                [0.85 0.30 0.20], 'FaceAlpha',0.15, 'EdgeColor','none');
        end
        plot(ax, rerpT, rows{r}(kc,:), 'Color',[0.85 0.30 0.20], 'LineWidth',1.5);
        xline(ax,0,'k--'); yline(ax,0,'-','Color',[.75 .75 .75]); grid(ax,'on');
        if r == 1
            ar = anatT(ismember(anatT.label, srcLab{kc}), :);
            if isempty(ar), t2 = channels{kc};
            else, t2 = sprintf('%s (%s)', channels{kc}, strjoin(unique(ar.group)','/')); end
            title(ax, t2, 'Interpreter','none','FontSize',8);
        end
        if kc == 1, ylabel(ax, sprintf('row %d', r)); end
    end
end
xlabel(tl, 'time from that kernel''s own event (s)');
title(tl, [{sprintf('%s b%d movies %s - cut/saccade/fixation cascade, %s', ...
    subID, block, mat2str(movies), referencing)}, ttl(:)'], 'Interpreter','none');

if isempty(isiSplineDf), splTag = 'nospl'; else, splTag = sprintf('spl%d', isiSplineDf); end
if usePrevIsFace, prevTag = '_prev'; else, prevTag = ''; end
if modelCut,     prevTag = [prevTag '_cut']; end
if modelSaccade, prevTag = [prevTag '_sac']; end
if splitCutByScene && modelCut, prevTag = [prevTag '_scene']; end
if concatMovies && numel(movies) > 1
    prevTag = [prevTag '_cat'];     % keep concatenated fits from overwriting
    if movieIntercept               % the per-movie-pooled files, and keep the
        prevTag = [prevTag 'mi'];   % two concatenated variants apart from each
    end                             % other. movieIntercept changes the design,
end                                 % so it has to change the filename: a run
                                    % with the movie dummies off silently
                                    % overwrote one with them on (2026-08-03).
if ~isempty(targetFs) && targetFs > 0
    % Same reason as _cat: a native-rate fit and a downsampled one are
    % different results and must not share a filename. An untagged file is
    % therefore native rate by definition, which is what every result
    % produced before 2026-08 is.
    prevTag = [prevTag sprintf('_fs%d', round(targetFs))];
end
stem = sprintf('%s_b%d_m%s_cascade_%s%s_%s', ...
    subID, block, strjoin(string(movies),'-'), splTag, prevTag, referencing);

png = fullfile(outDir, [stem '.png']);
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
fprintf('Figure -> %s\n', png);

outMat = fullfile(outDir, [stem '.mat']);
save(outMat, 'betaFace','betaInt','betaPrev','betaCut','betaCutFace','betaSacFace','betaSacL','rerpT','bootBandFace','bootBandCut','bootBandSac','channels','anatT', ...
    'srcLab','referencing','ufWin','ridgeLambda','isiSplineDf','usePrevIsFace', ...
    'modelCut','modelSaccade','cutTypes', ...
    'splitCutByFace','splitSaccadeByFace','splitFixationByFace','splitCutByScene', ...
    'concatMovies','movieIntercept','seamGapSec', ...
    'maxCutToSac','minCutToSac','maxSacToFix', ...
    'maxPrevGapSec','nFaceTot','nNonTot','movies','ambiguousMode', '-v7');
fprintf('Saved -> %s\n', outMat);

% --- guarantee bootstrap bands persist ------------------------------------
% A long nBoot run must never be lost. The combined save above has been seen
% to write EMPTY bootBand* fields (2026-07 incident) even though the bands
% were present in the workspace. So: (1) verify the main file kept them and
% rescue via -append if not, and (2) always write a dedicated sidecar with a
% fresh save (only numeric arrays; the operation that reliably persisted the
% NY931 bands). Downstream code should prefer the sidecar.
if ~isempty(bootBandFace)
    chk = load(outMat, 'bootBandFace');
    if isempty(chk.bootBandFace)
        warning('unfold_cascade_face:bootSave', ...
            'Combined save dropped bootstrap bands; rewriting via -append.');
        save(outMat, 'bootBandFace','bootBandCut','bootBandSac', '-append');
    end
    bootFile = fullfile(outDir, [stem '_bootbands.mat']);
    save(bootFile, 'bootBandFace','bootBandCut','bootBandSac', ...
         'rerpT','channels','betaFace', '-v7');
    fprintf('Bootstrap bands -> %s\n', bootFile);
    if saveBootRaw && exist('bootFace','var') && ~isempty(bootFace)
        rawFile = fullfile(outDir, [stem '_bootraw.mat']);
        bootFaceRaw = single(bootFace);
        bootCutRaw  = single(bootCut);
        bootSacRaw  = single(bootSac);
        nBootDone   = size(bootFace,1);
        save(rawFile, 'bootFaceRaw','bootCutRaw','bootSacRaw', ...
             'rerpT','channels','betaFace','nBootDone','ufWin', ...
             '-v7.3','-nocompression');
        d = dir(rawFile);
        fprintf('Raw bootstrap array -> %s  (%.0f MB)\n', rawFile, d.bytes/1e6);
        bootFaceRaw = []; bootCutRaw = []; bootSacRaw = [];
    end
    % the checkpoint is the only other copy of the raw array, so it is deleted
    % LAST -- after the sidecar above has been written and sized.
    if exist('ckptFile','var') && exist(ckptFile,'file')
        delete(ckptFile);
        fprintf('Checkpoint cleared -> %s\n', ckptFile);
    end
end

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

function [betaFace, betaInt, rerpT, betaPrev, betaCut, betaCutFace, betaSacFace, betaSacL] = fitUnfoldFace(MV, channels, fs, ufWin, ...
    ridgeLambda, isiSplineDf, usePrevIsFace, modelCut, modelSaccade, ...
    splitCutByFace, splitSaccadeByFace, splitFixationByFace, splitCutByScene, quiet, ...
    concatMovies, movieIntercept, seamGapSec)
% Fit the cut/saccade/fixation cascade and return the pooled kernels.
%
% TWO MODES.
%   concatMovies = false (legacy): one fit per movie, betas averaged across
%     movies weighted by each kernel's own effective sample size. Every cell
%     of every factor must be populated WITHIN a movie.
%   concatMovies = true: the movies are spliced into one continuous
%     recording, every latency shifted by that movie's sample offset, and the
%     design fitted ONCE. Cells pool across movies. Movie identity is carried
%     by dummy predictors on the fixation kernel (movieIntercept), so the
%     face contrast is adjusted for movie and cannot be biased by
%     between-movie differences in baseline or in face proportion.
%
% The pooling machinery below is kept in BOTH modes. With concatMovies the
% loop runs once, so the weighted average is over a single kernel and is the
% identity -- that is deliberate, it keeps one code path for beta extraction.
if nargin < 7  || isempty(usePrevIsFace), usePrevIsFace = false; end
if nargin < 8  || isempty(modelCut),      modelCut      = false; end
if nargin < 9  || isempty(modelSaccade),  modelSaccade  = false; end
if nargin < 10 || isempty(splitCutByFace),      splitCutByFace = false; end
if nargin < 11 || isempty(splitSaccadeByFace),  splitSaccadeByFace = false; end
if nargin < 12 || isempty(splitFixationByFace), splitFixationByFace = true; end
if nargin < 13 || isempty(splitCutByScene), splitCutByScene = false; end
if nargin < 14 || isempty(quiet), quiet = false; end
if nargin < 15 || isempty(concatMovies),   concatMovies   = true;  end
if nargin < 16 || isempty(movieIntercept), movieIntercept = true;  end
if nargin < 17 || isempty(seamGapSec),     seamGapSec = max(abs(ufWin)) + 0.1; end
nCh = numel(channels);

accFace = []; accInt = []; accPrev = []; accCut = []; accCutF = []; accSacF = []; accSacL = [];
wFaceS = 0; wIntS = 0; wPrevS = 0; wCutS = 0; wCutFS = 0; wSacFS = 0; wSacLS = 0; rerpT = [];

if concatMovies
    groups = {1:numel(MV)};          % one fit over every movie
else
    groups = num2cell(1:numel(MV));  % legacy: one fit per movie
end

for gi = 1:numel(groups)
    gidx = groups{gi};
    for q = 1:numel(gidx)
        assert(isequal(MV(gidx(q)).channels, channels), ['fitUnfoldFace: movie %d has a ' ...
            'different channel set from the reference; pooled betas would misalign.'], gidx(q));
    end
    nMov     = numel(gidx);
    movieLbl = strjoin(arrayfun(@(k) num2str(MV(k).movieNum), gidx, 'UniformOutput', false), '+');

    % ---- splice the movies into one continuous recording -----------------
    % Each movie's HGA already carries >= 1 s of real padding beyond its last
    % event (padSec = max(1, max|ufWin|+0.5), minus the trimmed filter
    % transient), and the seam gap adds max|ufWin| more, so no event's
    % deconvolution window can reach data belonging to another movie. Gap
    % samples get an all-zero design row and contribute nothing to X'X or X'Y.
    segLen = arrayfun(@(k) size(MV(k).hga,2), gidx);
    gapN   = round(max(0, seamGapSec) * fs);
    offs   = cumsum([0, segLen(1:end-1) + gapN]);
    nTot   = sum(segLen) + gapN*(nMov-1);
    dat    = zeros(nCh, nTot, 'like', MV(gidx(1)).hga);
    for q = 1:nMov
        dat(:, offs(q) + (1:segLen(q))) = MV(gidx(q)).hga;
    end

    % ---- pool the event lists, shifting latencies by the movie offset ----
    ev = struct('lat',[],'isFace',[],'prevIsFace',[],'isiPre',[],'sacLeft',[],'sacAmp',[]);
    cutLat = []; cutIsF = []; cutCat = {}; sacLat = []; sacIsF = []; movOf = [];
    for q = 1:nMov
        k = gidx(q); o = offs(q); ek = MV(k).ev;
        ev.lat        = [ev.lat;        ek.lat(:) + o];
        ev.isFace     = [ev.isFace;     ek.isFace(:)];
        ev.isiPre     = [ev.isiPre;     ek.isiPre(:)];
        ev.sacLeft    = [ev.sacLeft;    ek.sacLeft(:)];
        ev.sacAmp     = [ev.sacAmp;     ek.sacAmp(:)];
        if isfield(ek,'prevIsFace') && ~isempty(ek.prevIsFace)
            ev.prevIsFace = [ev.prevIsFace; ek.prevIsFace(:)];
        else
            ev.prevIsFace = [ev.prevIsFace; nan(numel(ek.lat),1)];
        end
        movOf  = [movOf;  repmat(q, numel(ek.lat), 1)];             %#ok<AGROW>
        cutLat = [cutLat; MV(k).cutLat(:) + o];                     %#ok<AGROW>
        cutIsF = [cutIsF; MV(k).cutIsF(:)];                         %#ok<AGROW>
        cc = MV(k).cutCat;
        if isempty(cc), cc = repmat({''}, numel(MV(k).cutLat), 1); end
        cutCat = [cutCat; cc(:)];                                   %#ok<AGROW>
        sacLat = [sacLat; MV(k).sacLat(:) + o];                     %#ok<AGROW>
        sacIsF = [sacIsF; MV(k).sacIsF(:)];                         %#ok<AGROW>
    end
    % Unfold wants events in time order. Within a movie they already are, and
    % offsets increase, so this only matters after a bootstrap resample.
    [ev.lat, oF]  = sort(ev.lat);
    ev.isFace     = ev.isFace(oF);     ev.prevIsFace = ev.prevIsFace(oF);
    ev.isiPre     = ev.isiPre(oF);     ev.sacLeft    = ev.sacLeft(oF);
    ev.sacAmp     = ev.sacAmp(oF);     movOf         = movOf(oF);
    [cutLat, oC]  = sort(cutLat); cutIsF = cutIsF(oC); cutCat = cutCat(oC);
    [sacLat, oS]  = sort(sacLat); sacIsF = sacIsF(oS);

    if numel(unique(ev.isFace)) < 2
        continue    % a bootstrap resample can lose a condition entirely
    end

    % ---- movie dummy predictors (movie 1 = reference) --------------------
    nMovD = 0;
    if movieIntercept && nMov > 1, nMovD = nMov - 1; end
    movDName = arrayfun(@(j) sprintf('movD%d', j), 1:nMovD, 'UniformOutput', false);
    keepD = true(1, nMovD);
    for j = 1:nMovD
        keepD(j) = any(movOf == j+1) && any(movOf ~= j+1);
    end
    movDName = movDName(keepD);
    movDLvl  = find(keepD) + 1;
    nMovD    = numel(movDName);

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
        evs(e).sacLeft = double(ev.sacLeft(e));
        evs(e).sacAmp  = ev.sacAmp(e);
        if usePrevIsFace
            evs(e).prevIsFace = double(ev.prevIsFace(e));
        end
        for j = 1:nMovD
            evs(e).(movDName{j}) = double(movOf(e) == movDLvl(j));
        end
    end

    nCut = numel(cutLat); nSac = numel(sacLat);

    % Cut and saccade events carry their own isFace value (from the landing
    % fixation) in a SEPARATE field. Using distinct field names per event
    % type keeps the three splits independent: turning one off does not
    % change the others.
    % Fixation events need the cut/saccade fields too, with NaN, BEFORE any
    % concatenation: MATLAB requires identical field sets on both sides of
    % [evs, ce]. Adding them afterwards is the bug this ordering avoids.
    for e = 1:nEv
        evs(e).cutFace = NaN; evs(e).sacFace = NaN;
    end

    if splitCutByScene && ~isempty(cutCat)
        isSC = strcmp(cutCat(:)', 'scene change');
        cutTypeV = repmat({'cut_cont'}, 1, nCut);
        cutTypeV(isSC) = {'cut_scene'};
    else
        cutTypeV = repmat({'cut'}, 1, nCut);
    end
    if nCut > 0
        ce = struct('latency', num2cell(cutLat(:).'), ...
                    'type',    cutTypeV, ...
                    'urevent', num2cell(nEv + (1:nCut)));
        [ce.isFace] = deal(NaN); [ce.isiPre] = deal(NaN);
        if usePrevIsFace, [ce.prevIsFace] = deal(NaN); end
        [ce.cutFace] = deal(NaN); [ce.sacFace] = deal(NaN);
        [ce.sacLeft] = deal(NaN);
        [ce.sacAmp] = deal(NaN);
        for j = 1:nMovD, [ce.(movDName{j})] = deal(NaN); end
        for e = 1:nCut, ce(e).cutFace = cutIsF(e); end
        ce  = orderfields(ce, evs);
        evs = [evs, ce];
    end
    if nSac > 0
        se = struct('latency', num2cell(sacLat(:).'), ...
                    'type',    repmat({'saccade'}, 1, nSac), ...
                    'urevent', num2cell(nEv + nCut + (1:nSac)));
        [se.isFace] = deal(NaN); [se.isiPre] = deal(NaN);
        if usePrevIsFace, [se.prevIsFace] = deal(NaN); end
        [se.cutFace] = deal(NaN); [se.sacFace] = deal(NaN);
        [se.sacLeft] = deal(NaN);
        [se.sacAmp] = deal(NaN);
        for j = 1:nMovD, [se.(movDName{j})] = deal(NaN); end
        for e = 1:nSac, se(e).sacFace = sacIsF(e); end
        se  = orderfields(se, evs);
        evs = [evs, se];
    end
    [~, ordE] = sort([evs.latency]);
    evs = evs(ordE);
    for e = 1:numel(evs), evs(e).urevent = e; end
    EEG.event = evs; EEG.urevent = evs;

    % ---- formulas, one per kernel ----------------------------------------
    % A split is only possible if BOTH levels are present among that event
    % type's labelled events; a movie can easily have all-face or all-nonface
    % cuts, which would make the column constant and the design singular.
    if ~isempty(isiSplineDf)
        assert(isiSplineDf >= 4, ...
            'isiSplineDf must be >= 4 or [] to disable. Got %d.', isiSplineDf);
    end
    useSpline = ~isempty(isiSplineDf) && nEv > 4*isiSplineDf;

    usePrev = usePrevIsFace && numel(unique(ev.prevIsFace)) > 1;
    if usePrevIsFace && ~usePrev && ~quiet
        warning('prevIsFace is constant for movies %s; dropping that term.', movieLbl);
    end

    fixTerms = {'1','isFace'};
    if usePrev,   fixTerms{end+1} = 'prevIsFace'; end
    if numel(unique(ev.sacLeft)) > 1, fixTerms{end+1} = 'sacLeft'; end   % leftward vs rightward incoming saccade
    sacAmpSplineDf = 5;   % B-spline df for incoming saccade amplitude (Dimigen & Ehinger 2021)
    if ~isempty(sacAmpSplineDf) && nEv > 4*sacAmpSplineDf && numel(unique(ev.sacAmp)) > sacAmpSplineDf
        fixTerms{end+1} = sprintf('spl(sacAmp,%d)', sacAmpSplineDf);
    end
    if useSpline, fixTerms{end+1} = sprintf('spl(isiPre,%d)', isiSplineDf); end
    for j = 1:nMovD, fixTerms{end+1} = movDName{j}; end   %#ok<AGROW>
    if ~splitFixationByFace
        fixTerms(strcmp(fixTerms,'isFace')) = [];
    end
    fixFormula = ['y ~ ' strjoin(fixTerms, ' + ')];

    etypes = {{'fixation'}};
    forms  = {fixFormula};

    canSplitCut = splitCutByFace && nCut > 0 && ...
        numel(unique(cutIsF(~isnan(cutIsF)))) > 1;
    if nCut > 0
        % One kernel per cut type present. With splitCutByScene this gives
        % cut_scene and cut_cont their own kernels; otherwise a single 'cut'.
        uct = unique(cutTypeV, 'stable');
        for q = 1:numel(uct)
            etypes{end+1} = uct(q);                       %#ok<AGROW>
            if canSplitCut
                forms{end+1} = 'y ~ 1 + cutFace';         %#ok<AGROW>
            else
                forms{end+1} = 'y ~ 1';                   %#ok<AGROW>
            end
        end
        if splitCutByFace && ~canSplitCut && ~quiet
            warning(['cutFace has <2 levels for movies %s; cut kernel ' ...
                     'left unsplit.'], movieLbl);
        end
    end

    canSplitSac = splitSaccadeByFace && nSac > 0 && ...
        numel(unique(sacIsF(~isnan(sacIsF)))) > 1;
    if nSac > 0
        if canSplitSac
            forms{end+1} = 'y ~ 1 + sacFace';
        else
            forms{end+1} = 'y ~ 1';
        end
        etypes{end+1} = {'saccade'};
    end

    cfgDesign = struct('eventtypes', {etypes}, 'formula', {forms});
    if ~quiet
        fprintf('  movies %s: %d fixations (%d face), %d cuts, %d saccades, %d movie dummies\n', ...
            movieLbl, nEv, sum(ev.isFace==1), nCut, nSac, nMovD);
        fprintf('  design:\n');
        for q = 1:numel(etypes)
            fprintf('    %-9s %s\n', etypes{q}{1}, forms{q});
        end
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
    iCut     = find(contains(pn, 'intercept') & startsWith(pe, 'cut'));
    iCutFace = find(strcmp(pn, 'cutface'), 1);
    iSacFace = find(strcmp(pn, 'sacface'), 1);
    iSacL    = find(strcmp(pn, 'sacleft') & isFix, 1);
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
    iCutOK = iCut(iCut <= nBetaPred);
    if ~isempty(iCutOK)
        % average across cut kernels when split by scene category
        bC = squeeze(mean(ufr.beta(:,:,iCutOK), 3));
    else
        bC = nan(size(bF));
    end
    % the two new comparisons: does the CUT response, and the SACCADE
    % response, differ by whether the eyes are about to land on a face
    if ~isempty(iCutFace) && iCutFace <= nBetaPred
        bCF = squeeze(ufr.beta(:,:,iCutFace));
    else
        bCF = nan(size(bF));
    end
    if ~isempty(iSacFace) && iSacFace <= nBetaPred
        bSF = squeeze(ufr.beta(:,:,iSacFace));
    else
        bSF = nan(size(bF));
    end

    if ~isempty(iSacL) && iSacL <= nBetaPred
        bSL = squeeze(ufr.beta(:,:,iSacL));
    else
        bSL = nan(size(bF));
    end

    % Per-kernel weights: pool each kernel by ITS OWN effective sample size,
    % not the fixation balance. Face contrasts use the smaller of the two
    % label cells; intercepts use the event count.
    wFix  = min(sum(ev.isFace), sum(~ev.isFace));   % fixation face contrast
    wCut  = nCut;                                    % cut intercept
    wCutF = min(sum(cutIsF==1), sum(cutIsF==0));     % cut face contrast
    wSacF = min(sum(sacIsF==1), sum(sacIsF==0));     % saccade face contrast
    wSacL = min(sum(ev.sacLeft==1), sum(ev.sacLeft==0)); % fixation left/right contrast

    if isempty(accFace)
        Z = zeros(size(bF));
        accFace = Z; accInt = Z; accPrev = Z; accCut = Z; accCutF = Z; accSacF = Z; accSacL = Z;
    end
    % keep every accumulator (and rerpT) on the common length
    L = min(size(accFace,2), size(bF,2));
    accFace = accFace(:,1:L); accInt = accInt(:,1:L); accPrev = accPrev(:,1:L);
    accCut  = accCut(:,1:L);  accCutF = accCutF(:,1:L); accSacF = accSacF(:,1:L); accSacL = accSacL(:,1:L);
    rerpT   = rerpT(1:L);
    % Add each kernel only when it is finite for THIS movie. A movie whose
    % cuts/saccades cannot be face-split contributes NaN there; skipping it
    % keeps that NaN from wiping out the pooled kernel, while the movie's
    % fixation kernel still counts.
    [accFace,wFaceS] = addKernel(accFace, wFaceS, bF(:,1:L),  wFix);
    [accInt, wIntS ] = addKernel(accInt,  wIntS,  bI(:,1:L),  wFix);
    [accPrev,wPrevS] = addKernel(accPrev, wPrevS, bP(:,1:L),  wFix);
    [accCut, wCutS ] = addKernel(accCut,  wCutS,  bC(:,1:L),  wCut);
    [accCutF,wCutFS] = addKernel(accCutF, wCutFS, bCF(:,1:L), wCutF);
    [accSacF,wSacFS] = addKernel(accSacF, wSacFS, bSF(:,1:L), wSacF);
    [accSacL,wSacLS] = addKernel(accSacL, wSacLS, bSL(:,1:L), wSacL);
end

assert(wFaceS > 0, 'No movie (or movie group) produced a usable fixation fit.');
betaFace    = accFace / wFaceS;
betaInt     = safeDiv(accInt,  wIntS);
betaPrev    = safeDiv(accPrev, wPrevS);
betaCut     = safeDiv(accCut,  wCutS);
betaCutFace = safeDiv(accCutF, wCutFS);
betaSacFace = safeDiv(accSacF, wSacFS);
betaSacL    = safeDiv(accSacL, wSacLS);
end

% -------------------------------------------------------------------------
function [acc, ws] = addKernel(acc, ws, b, w)
% Add w*b to a running weighted sum, skipping this movie when its kernel is
% non-finite (cuts/saccades that could not be split by face give NaN there)
% or carries zero weight -- so one bad movie cannot turn the pooled kernel
% into NaN, while its other kernels still count.
if w > 0 && ~isempty(b) && all(isfinite(b(:)))
    acc = acc + w*b;
    ws  = ws + w;
end
end

% -------------------------------------------------------------------------
function m = safeDiv(acc, ws)
% Weighted mean, or NaN(size) when no movie contributed (the figure/save code
% already treats an all-NaN kernel as "not estimated").
if ws > 0, m = acc / ws; else, m = nan(size(acc)); end
end

% -------------------------------------------------------------------------
function EEG = ridgeGlmfit(EEG, lambdaMult, quiet, checkOrder)
% COPIED from unfold_saccade_theta.m, with a quiet flag added so the
% bootstrap does not print thousands of lines. Keep the two in sync.
%
% checkOrder gates the beta_dc ordering check near the bottom. It defaults to
% ~quiet: ON for the single full-data fit, OFF inside the bootstrap. Defaulting
% off the flag that is already threaded means no call site changes. See the
% comment at the check itself for why running it per iteration was harmful.
if nargin < 3, quiet = false; end
if nargin < 4, checkOrder = ~quiet; end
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
d0  = diag(XtX).';              % original diagonal, kept as a 1 x P row

% Add the ridge penalty ON THE DIAGONAL, IN PLACE. Written the natural way,
% XtX + lam*diag(double(penalize)) materialises two more dense P x P
% matrices. At 512 Hz P is ~6,800 and each copy is 366 MB, so nobody
% notices; at the native 2048 Hz P is ~27,000, each copy is 5.8 GB, and the
% fit dies with "Out of memory" before it ever reaches the solve.
XtX(1:P+1:end) = d0 + lam * double(penalize(:)).';
[Rc,pchol] = chol(XtX);
if pchol == 0
    betaFlat = Rc \ (Rc.' \ XtY);
else
    betaFlat = XtX \ XtY;
end
clear Rc                        % another 5.8 GB at 2048 Hz; unused below
betaFlat = betaFlat.';

betaRidge = reshape(betaFlat, nChan, nBasis, nPred);
assert(isequal(size(betaRidge), size(betaRef)), ...
    'ridgeGlmfit: reshaped ridge beta shape ~= uf_glmfit beta shape.');

% Ordering check: re-solve with a negligible ridge, so beta0 should
% reproduce uf_glmfit's beta. XtX now carries the ridge on its diagonal, so
% restore it from d0 in place rather than forming XtX + epsChk*eye(P) --
% eye(P) alone is 5.8 GB at 2048 Hz. mean(d0), not mean(diag(XtX)), because
% the live diagonal is no longer the original one.
%
% WHY THIS IS GATED (added after the first nBoot=400 run, 2026-08-03).
% The check is a test of a STATIC property of the code -- whether the
% reshape(betaFlat, nChan, nBasis, nPred) above lays the coefficients out in
% the same order uf_glmfit does. That is either right or wrong; it cannot be
% right on one design and wrong on the next. So it needs to run once per
% configuration, on the full-data fit, and nowhere else.
%
% Running it inside the bootstrap threw away 124 of NY931's 400 refits. The
% failures were not an ordering bug. betaRef comes from uf_glmfit, which
% solves with lsmr -- an ITERATIVE solver that stops on a residual criterion
% (the log shows it halting after 60-80 iterations). On a resampled design,
% where sampling with replacement leaves some spline basis functions with
% little support, a small residual still permits a large coefficient error
% along the near-null directions, so betaRef is simply a loose solution
% there. The evidence: both full-data fits passed at rel err 1.7e-03 and
% 8.8e-04 through this same code, while the 124 failures formed a smooth
% continuum from 0.054 to 0.67 (median 0.15) -- a convergence-quality
% distribution, not the constant O(1) signature a wrong reshape would give.
%
% It was harmful in two ways. betaRidge is computed by direct Cholesky above
% and never touches betaRef except to read its shape, so every discarded
% iteration had a perfectly good ridge fit. And the discard was not random:
% it selected on how ill-conditioned that particular resample was, which is
% the same property that drives how extreme its beta is -- so the surviving
% subsample is not the bootstrap distribution we meant to draw. The loss rate
% also varied by subject (31% for NY931, ~4% for NY946), which would have
% left the group with per-subject CIs built on different effective nBoot for
% a reason having nothing to do with the data.
%
% Skipping it also removes a second full dense P x P solve from every
% iteration, on top of the Cholesky we actually need.
if checkOrder
    epsChk = 1e-6 * mean(d0);
    XtX(1:P+1:end) = d0 + epsChk;
    beta0  = reshape((XtX \ XtY).', nChan, nBasis, nPred);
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


% -------------------------------------------------------------------------
function MVb = resampleMovies(MV, S)
% Apply one pre-drawn bootstrap resample (S, from IDX{b}) to the per-movie
% event lists. Split out of the loop body so the parfor stays readable and so
% drawing the indices is cleanly separated from applying them. Events are
% re-sorted by latency because Unfold needs a monotonic event list; every label
% vector is reordered with the SAME permutation, so a resampled fixation keeps
% its own isFace / sacLeft / sacAmp and gets an ISI from its new neighbours.
MVb = MV;
for mi = 1:numel(MVb)
    pick = S(mi).pick;
    [lb, so] = sort(MVb(mi).ev.lat(pick));
    MVb(mi).ev.lat        = lb;
    MVb(mi).ev.isFace     = MVb(mi).ev.isFace(pick(so));
    MVb(mi).ev.prevIsFace = MVb(mi).ev.prevIsFace(pick(so));
    MVb(mi).ev.sacLeft    = MVb(mi).ev.sacLeft(pick(so));
    MVb(mi).ev.sacAmp     = MVb(mi).ev.sacAmp(pick(so));
    ii = [NaN; diff(lb)]/MVb(mi).fs;
    ii(isnan(ii)) = median(ii,'omitnan');
    MVb(mi).ev.isiPre = ii;
    pc = S(mi).pc;
    if ~isempty(pc)
        [cl, sc] = sort(MVb(mi).cutLat(pc));
        MVb(mi).cutLat = cl;
        MVb(mi).cutIsF = MVb(mi).cutIsF(pc(sc));
        if ~isempty(MVb(mi).cutCat)
            MVb(mi).cutCat = MVb(mi).cutCat(pc(sc));
        end
    end
    ps = S(mi).ps;
    if ~isempty(ps)
        [sl, ss] = sort(MVb(mi).sacLat(ps));
        MVb(mi).sacLat = sl;
        MVb(mi).sacIsF = MVb(mi).sacIsF(ps(ss));
    end
end
end