function unfold_saccade_theta(subID, block, moviesToPool)
%UNFOLD_SACCADE_THETA  Deconvolved saccade-locked theta over a long window.
%
%   unfold_saccade_theta('NY961', 2, [1 2 3 4 5])
%
%   Uses the Unfold toolbox to model the continuous iEEG as a linear sum of
%   overlapping saccade responses, so ALL saccades are kept (no ISI gate) and
%   the analysis window can run past the mean ISI. Window here is asymmetric,
%   [-0.5 1.0] s, which is impossible to reach by exclusion (nearly every epoch
%   at +1 s contains a following saccade).
%
%   TWO outputs per target contact:
%     (1) Deconvolved EVOKED response (rERP): the overlap-corrected saccade-
%         locked time-domain average. This is exactly what the GLM estimates.
%     (2) Overlap-corrected TFR (power + ITPC): computed by removing each
%         event's MODELLED (evoked) overlap from the continuous signal, then
%         re-epoching and running the same Morlet TFR as the main pipeline.
%         IMPORTANT: this corrects the EVOKED overlap only. Induced power and
%         ITPC are not in the linear model, so residual induced overlap can
%         remain. Label figures "evoked-overlap-corrected", not "overlap-free".
%
%   Pooling is per-movie, same as compare_reref_theta_pooled.m: each movie is
%   its own continuous segment, fit separately, then pooled at the epoch/sum
%   level. No raw concatenation across movies.
%
%   Model: intercept-only, y ~ 1 (one saccade response). Face/non-face predictor
%   is added later by extending cfgDesign.formula and the event struct.
%
%   Requires: Unfold (uf_* on path) plus this repo's front-end helpers
%   (ieeg_common, ieeg_reref, loadMovieWindow, tobiiToEDF) on the path. Does NOT
%   need EEGLAB core: the EEG struct is built by hand (makeEEG) and events are
%   pre-sorted, so eeg_emptyset / eeg_checkset are not called. If a uf_* function
%   still errors on a missing eeg_* (Unfold bundles only a partial EEGLAB), add a
%   passthrough shim eeg_checkset.m on the path: function EEG=eeg_checkset(EEG,~), end

if nargin < 1, subID = 'NY939'; end
if nargin < 2, block = 2; end
if nargin < 3, moviesToPool = [1 2 3 4 5]; end

%% ---- config (mirror compare_reref_theta_pooled.m) -----------------------
taskDir  = sprintf(['\\\\research-cifs.nyumc.org\\Research\\liua05lab\\liua05labspace\\' ...
    'R01_Naturalistic_learning\\%s\\tasks\\%s_FilmFest_Block%d-ECoG'], subID, subID, block);
% taskDir  = sprintf(['\\\\research-cifs.nyumc.org\\Research\\liua05lab\\liua05labspace\\' ...
%     'R01_Naturalistic_learning\\%s\\tasks\\%s_FilmFest_Block1-ECoG'], subID, subID);

timesDir = 'D:\Data\eyetracking_data\natus_triggers';
fixDir   = 'D:\Data\eyetracking_data\sac_fix';
outDir   = 'D:\Data\eyetracking_data\pooled_compare';
if ~exist(outDir,'dir'), mkdir(outDir); end

applyNotch  = true;

% ---- TFR / theta target channels ----------------------------------------
% If tfrChannels is a NON-EMPTY list, those exact channels are used. If it is
% left EMPTY, the targets are auto-selected for THIS subject from the
% exportMTLContacts census (…_contacts.csv): all of that subject's MTL contacts
% EXCEPT the census groups listed in dropGroups. Fusiform (FUS) is dropped for
% the theta analysis. Labels come back EDF-style (zero-padding stripped).
tfrChannels   = {};                      % {} = auto from census (drop FUS), or hardcode e.g.
                                         % {'B''1','B''2','B3','B4','E''1','E''2','D1','D2'}
mtlCensusFile = 'D:\Data\eyetracking_data\dk_d3_T1-based\MTL_contacts_census_contacts.csv';
coordFile     = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');  % per-subject anatomy, for WM referencing
dropGroups    = {''};                 % census groups excluded from the theta targets

ufWin       = [-0.5 1.0];        % DISPLAY window (what gets saved/plotted), s.
                                 % Asymmetric: -0.5 s pre to +1.0 s post-saccade,
                                 % long enough to watch the theta reset settle.
tfrPad      = 1.25;              % s of extra data each side for wavelet support.
                                 % The TFR is COMPUTED on [ufWin +/- tfrPad] so
                                 % every displayed time point has a full wavelet
                                 % under it, then cropped back to ufWin -- this is
                                 % what removes the low-freq edge glow.
                                 % Sizing rule: morletWavelet truncates at +/-3*sigma
                                 % = 3*nCyc/(2*pi*f) s each side, largest at the LOW
                                 % freq floor. At the 2 Hz floor with 5 cycles that is
                                 % 3*5/(2*pi*2) = 1.19 s, so pad must be >= ~1.2 s or
                                 % the 2-4 Hz band is edge-corrupted at the window
                                 % edges. 1.25 covers it (asserted below). If you drop
                                 % the freqRange floor to 1 Hz, raise pad to >= 2.4 s.
thetaBand   = [4 8];
freqRange   = [2 30];            % TFR frequency range (Hz). 2 Hz floor; if you lower
                                 % it, raise tfrPad to match (see the sizing rule
                                 % above) or the low band is edge-corrupted.
nFreq       = 40;
tfrCycles   = 5;                 % keep at 5: comparable to gated pipeline + prior
                                 % runs. NOTE: at 1 Hz a 5-cycle wavelet is 5 s
                                 % long, so the low band's TIME localization is
                                 % coarse (~+/-0.5 s). If you need sharper timing
                                 % on the low band specifically, drop to 3 cycles
                                 % (trades frequency precision for time precision).
baselineWin = [-0.4 -0.1];       % for TFR z-scoring, inside the pre-saccade span
methods     = {'CMR','BIP','WM'};

% ---- rERP rescue (regularized deconvolution) ---------------------------
% The raw rERP rings across the whole window (incl. pre-saccade) because
% saccades form a near-periodic ~250 ms train -> neighbouring design columns
% are collinear. Two-part fix:
%   (1) ISI-spline predictor: absorbs systematic timing so the intercept is
%       cleaner (y ~ 1 + spl(isiPre, isiSplineDf)).
%   (2) Ridge on the time-expanded design: shrinks the residual high-variance
%       swings. lambda chosen relative to mean diagonal of X'X so it is
%       scale-aware; intercept/DC column is NOT penalized.
useRescue    = true;             % false -> old plain uf_glmfit (unregularized)
ridgeLambda  = 2.0;              % penalty as a MULTIPLE of mean(diag(XtX)); 0.3-3 sane.
                                 % Bumped from 1.0 to 2.0 to flatten the residual
                                 % pre-t=0 broadband drift seen on D2/D3. Theta-
                                 % filtered traces are insensitive to this (the
                                 % bandpass already suppresses slow drift).
isiSplineDf  = 5;                % spline basis functions on isiPre; [] to disable spline
thetaFiltBand= [4 8];            % band for the theta-filtered time-domain trace

% ---- ClusterFix onset correction --------------------------------------
% ClusterFix runs its velocity threshold on a smoothed eye trace, so the
% detected saccade onset lands a few samples EARLIER than the true motion
% onset. Empirically on this recording the bias is ~3 samples at the EYE
% TRACKER rate (120 Hz), which is ~25 ms. That is NOT the same as 3
% samples at the iEEG rate (~1.5 ms at fs=2048). Configure it in eye-
% tracker samples here and let fitOneMovieUnfold convert to iEEG samples
% using the eye-tracker rate you set below. Set to 0 to disable.
%
% Sign: POSITIVE moves the detected onset LATER in time (fixes the early
% detection). Negative moves earlier.
%
% Why this matters: ITPC is measured at t=0 and the theta-filtered trace's
% first cycle is counted from t=0. A uniform 25 ms early-detection bias
% smears the ITPC peak and shifts the burst onset by roughly 1/6 of a
% theta cycle at 6.5 Hz. Correcting it should TIGHTEN the ITPC peak.
saccadeOnsetShiftEyeSamples = 3;         % eye-tracker samples to shift onsets by
eyeTrackerFsHz              = 120;       % ClusterFix input rate (Neon interpolated)

freqs     = logspace(log10(freqRange(1)), log10(freqRange(2)), nFreq);
% Guard: the Morlet half-support (3*sigma) at the LOW freq floor must fit inside
% tfrPad, or the displayed window edges are wavelet-edge-corrupted. Tying the
% check to freqRange(1) means a future floor change cannot silently reintroduce
% the low-freq edge glow.
waveletHalfSec = 3*tfrCycles/(2*pi*freqRange(1));
assert(tfrPad >= waveletHalfSec, ...
    ['tfrPad (%.2f s) < Morlet half-support at %g Hz (%.2f s): raise tfrPad to ' ...
     '>= %.2f s or raise the freqRange floor.'], ...
    tfrPad, freqRange(1), waveletHalfSec, waveletHalfSec);
thetaMask = freqs>=thetaBand(1) & freqs<=thetaBand(2);
% window stamp in the tag so different windows do not overwrite each other's files
winTag  = sprintf('w%dto%d', round(ufWin(1)*1000), round(ufWin(2)*1000));
poolTag = sprintf('b%d_pooled_%s', block, winTag);

% Resolve TFR/theta targets: an explicit tfrChannels list wins; otherwise pull
% this subject's MTL contacts from the exportMTLContacts census, minus dropGroups.
if isempty(tfrChannels)
    tfrChannels = mtlTargetsFromCensus(subID, mtlCensusFile, dropGroups);
    fprintf('TFR targets auto-selected from MTL census for %s (dropped %s): %d channel(s)\n  %s\n', ...
        subID, strjoin(dropGroups,'/'), numel(tfrChannels), strjoin(tfrChannels,' '));
end
assert(~isempty(tfrChannels), ...
    'No TFR target channels for %s (census empty after dropping %s?).', subID, strjoin(dropGroups,'/'));

%% ---- PASS 1: per movie, fit GLM, accumulate rERP + corrected TFR --------
% Accumulators are running sums over movies (rERP) and over trials (TFR),
% memory-safe, same spirit as the main pipeline.
POOL = struct();
nSacTotal = 0; nMovies = 0;
tt = [];  % epoch time vector, set on first movie

for mv = moviesToPool
    L = fitOneMovieUnfold(subID, block, mv, taskDir, timesDir, fixDir, ...
        methods, ufWin, tfrPad, freqs, thetaMask, tfrCycles, baselineWin, tfrChannels, applyNotch, ...
        useRescue, ridgeLambda, isiSplineDf, saccadeOnsetShiftEyeSamples, eyeTrackerFsHz, coordFile);
    if isempty(L), continue; end
    nMovies = nMovies + 1;
    if isempty(tt), tt = L.tt; chanList = L.chanList; rerpT = L.rerpT; end

    for m = 1:numel(methods)
        nm = methods{m};
        if ~isfield(POOL, nm)
            POOL.(nm).rerpSum = repmat({zeros(1,numel(rerpT))}, 1, numel(chanList));
            POOL.(nm).rerpN   = zeros(1, numel(chanList));
            POOL.(nm).powSum  = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
            POOL.(nm).phSum   = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
            POOL.(nm).tfrN    = zeros(1, numel(tfrChannels));
        end
        % rERP (deconvolved evoked), one beta per channel -> pool by movie mean
        for kc = 1:numel(chanList)
            if L.(nm).rerpN(kc) > 0
                POOL.(nm).rerpSum{kc} = POOL.(nm).rerpSum{kc} + L.(nm).rerp{kc};
                POOL.(nm).rerpN(kc)   = POOL.(nm).rerpN(kc) + 1;
            end
        end
        % overlap-corrected TFR sums, per target
        for t = 1:numel(tfrChannels)
            POOL.(nm).powSum{t} = POOL.(nm).powSum{t} + L.(nm).powSum{t};
            POOL.(nm).phSum{t}  = POOL.(nm).phSum{t}  + L.(nm).phSum{t};
            POOL.(nm).tfrN(t)   = POOL.(nm).tfrN(t)   + L.(nm).tfrN(t);
        end
    end
    nSacTotal = nSacTotal + L.nSac;
    fprintf('  movie %d: %d saccades (pool now %d)\n', mv, L.nSac, nSacTotal);
end
fprintf('PASS 1 done. Pooled saccades: %d across %d movies\n', nSacTotal, nMovies);

%% ---- finalize: mean rERP, ITPC + mean power -----------------------------
R = struct();
for m = 1:numel(methods)
    nm = methods{m};
    R.(nm).rerp = cell(1,numel(chanList));
    for kc = 1:numel(chanList)
        n = max(POOL.(nm).rerpN(kc),1);
        R.(nm).rerp{kc} = POOL.(nm).rerpSum{kc} / n;
    end
    R.(nm).pow  = cell(1,numel(tfrChannels));
    R.(nm).itpc = cell(1,numel(tfrChannels));
    for t = 1:numel(tfrChannels)
        N = max(POOL.(nm).tfrN(t),1);
        R.(nm).pow{t}  = POOL.(nm).powSum{t} / N;              % mean z-power, nFreq x nTime
        R.(nm).itpc{t} = abs(POOL.(nm).phSum{t}) / N;          % ITPC, nFreq x nTime
    end
end

%% ---- save FIRST (before plotting) so a figure bug never costs the compute -
Tfr = struct('freqs',freqs,'t',tt,'channels',{tfrChannels}, ...
    'numCycles',tfrCycles,'thetaBand',thetaBand);
for m = 1:numel(methods)
    nm = methods{m};
    Tfr.(nm).pow  = R.(nm).pow;
    Tfr.(nm).itpc = R.(nm).itpc;
end
Rerp = struct('t', rerpT, 'channels', {chanList});
for m = 1:numel(methods), Rerp.(methods{m}) = R.(methods{m}).rerp; end
% Config snapshot so replots and readers can see exactly what was used.
cfg = struct('ridgeLambda', ridgeLambda, ...
             'isiSplineDf', isiSplineDf, ...
             'saccadeOnsetShiftEyeSamples', saccadeOnsetShiftEyeSamples, ...
             'eyeTrackerFsHz', eyeTrackerFsHz, ...
             'saccadeOnsetShiftMs', 1000*saccadeOnsetShiftEyeSamples/eyeTrackerFsHz, ...
             'useRescue', useRescue, ...
             'tfrCycles', tfrCycles, ...
             'thetaBand', thetaBand, ...
             'baselineWin', baselineWin, ...
             'tfrPad', tfrPad);
save(fullfile(outDir, sprintf('%s_%s_unfold_compare.mat', subID, poolTag)), ...
    'R','Tfr','Rerp','chanList','tt','thetaBand','tfrChannels','nSacTotal','ufWin','cfg','-v7.3');
fprintf('Saved %s_%s_unfold_compare.mat\n', subID, poolTag);

%% ---- figures: rERP (long window) + corrected TFR per target -------------
plotResults(R, methods, chanList, tfrChannels, rerpT, tt, freqs, thetaBand, ...
    subID, poolTag, nSacTotal, outDir);
end

%% ========================================================================
function L = fitOneMovieUnfold(subID, block, movieNum, taskDir, timesDir, fixDir, ...
    methods, ufWin, tfrPad, freqs, thetaMask, tfrCycles, baselineWin, tfrChannels, applyNotch, ...
    useRescue, ridgeLambda, isiSplineDf, saccadeOnsetShiftEyeSamples, eyeTrackerFsHz, coordFile)
L = [];
if nargin < 19 || isempty(saccadeOnsetShiftEyeSamples), saccadeOnsetShiftEyeSamples = 0; end
if nargin < 20 || isempty(eyeTrackerFsHz),              eyeTrackerFsHz = 120;           end
[startSec, endSec] = loadMovieWindow(timesDir, subID, block, movieNum);
edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block%d.EDF', subID, block));
% edfPath = fullfile(taskDir, sprintf('%s_FilmFest_Block1&2.EDF', subID));
if exist(edfPath,'file')~=2
    hits = dir(fullfile(taskDir,'**','*.EDF')); if isempty(hits), return; end
    edfPath = fullfile(hits(1).folder, hits(1).name);
end
% Load enough EDF margin that even a saccade near a movie boundary has a
% full padded TFR epoch of loaded data on both sides. PadSec must cover the
% largest reach = |ufWin| + tfrPad; tie it to tfrPad so the two never drift.
padSec = max(1, tfrPad + max(abs(ufWin)) + 0.1);
D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', padSec, 'ApplyNotch', applyNotch);
fs = D.fs;

% saccades -> sample indices into D.data (NO ISI gate: keep all)
fixStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
fpath = fullfile(fixDir, [fixStem '_fix.mat']);
if exist(fpath,'file')~=2, warning('no _fix.mat for movie %d', movieNum); return; end
Sfx = load(fpath);
[sacTable, tobiiOnsetUs] = getSaccades(Sfx);
edfSec  = tobiiToEDF(sacTable.start_tobii_us, startSec, tobiiOnsetUs, fs);
sacSamp = round((edfSec - D.t(1))*fs) + 1;
% ClusterFix early-detection correction. Config is in EYE-TRACKER samples;
% convert to iEEG samples using fs (the iEEG rate) and eyeTrackerFsHz (the
% ClusterFix input rate). Do this BEFORE the range clip so any saccades
% near the boundary that would fall outside the trace after shifting are
% dropped by the clip, keeping downstream slot counts consistent.
shiftMs        = 1000 * saccadeOnsetShiftEyeSamples / eyeTrackerFsHz;
shiftIeegSamps = round(saccadeOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));
if shiftIeegSamps ~= 0
    sacSamp = sacSamp + shiftIeegSamps;
end
sacSamp = sacSamp(sacSamp>=1 & sacSamp<=size(D.data,2));
sacSamp = sort(sacSamp(:));
if numel(sacSamp) < 5, warning('movie %d: only %d saccades, skipping', movieNum, numel(sacSamp)); return; end
fprintf('movie %d: %d saccades (ClusterFix onset shift = %+d eye samp @%g Hz = %+0.2f ms = %+d iEEG samp @%g Hz)\n', ...
    movieNum, numel(sacSamp), saccadeOnsetShiftEyeSamples, eyeTrackerFsHz, shiftMs, shiftIeegSamps, fs);

% references (deterministic, per movie) -- full montage
[datCMR, labCMR] = ieeg_reref(D.data, D.labels, 'median');
[datBIP, labBIP] = ieeg_reref(D.data, D.labels, 'bipolar');

% DISPLAY window (what gets saved/plotted)
win  = round(ufWin(1)*fs):round(ufWin(2)*fs);
tt   = win/fs;
% PADDED window for TFR computation: extend by tfrPad each side so every
% displayed time point has full wavelet support. Cropped back to `win` below.
winTfr = round((ufWin(1)-tfrPad)*fs):round((ufWin(2)+tfrPad)*fs);
ttTfr  = winTfr/fs;
% exact crop: the display samples are a contiguous block inside winTfr.
% Match by sample offset (integers), not float time, so counts line up exactly.
[~, cropStart] = ismember(win(1),   winTfr);
cropIdx = cropStart:(cropStart + numel(win) - 1);
assert(cropIdx(end) <= numel(winTfr), 'tfr crop exceeds padded window');
baseMaskTfr = ttTfr>=baselineWin(1) & ttTfr<=baselineWin(2);  % baseline on padded grid
chanList = labCMR(:)';                    % full montage channel list (CMR labels)

L = struct(); L.fs=fs; L.tt=tt; L.chanList=chanList; L.nSac=numel(sacSamp);
L.movieNum = movieNum; L.rerpT = [];   % set below from uf_condense

MM = {'CMR', datCMR, labCMR; 'BIP', datBIP, labBIP};
if ismember('WM', methods)
    wmRefMap = buildWmRefMap(coordFile, 'Labels', D.labels, 'Verbose', false);
    [datWM, labWM] = ieeg_reref(D.data, D.labels, 'wmref', wmRefMap);
    MM = [MM; {'WM', datWM, labWM}];
end
for m = 1:size(MM,1)
    nm = MM{m,1}; dat = MM{m,2}; lab = MM{m,3};

    % ---- build EEG struct (full montage), no EEGLAB core needed ----
    EEG = makeEEG();                       % local, avoids eeg_emptyset
    EEG.data   = dat;                     % channels x time
    EEG.srate  = fs;
    EEG.nbchan = size(dat,1);
    EEG.pnts   = size(dat,2);
    EEG.trials = 1;
    EEG.xmin   = 0;
    EEG.xmax   = (EEG.pnts-1)/fs;
    EEG.times  = (0:EEG.pnts-1)/fs*1000;
    EEG.chanlocs = struct('labels', lab(:)');

    % events: one 'saccade' per sacSamp (latency in samples, 1-based), sorted.
    % Sorting by latency replaces what eeg_checkset('eventconsistency') did.
    ss = sort(sacSamp(:));
    isiPre = [NaN; diff(ss)] / fs;         % s to previous saccade (NaN for first)
    isiPre(isnan(isiPre)) = median(isiPre,'omitnan');  % fill 1st-saccade NaN so
                                           % the spline design has no NaN rows
    ev = struct('latency', num2cell(ss.'), ...
                'type',    repmat({'saccade'}, 1, numel(ss)), ...
                'urevent', num2cell(1:numel(ss)));
    % attach isiPre so an ISI-spline predictor can read it
    for e = 1:numel(ev), ev(e).isiPre = isiPre(e); end
    EEG.event   = ev;
    EEG.urevent = ev;

    % ---- Unfold: design -> time-expand -> fit ----
    useSpline = useRescue && ~isempty(isiSplineDf) && isiSplineDf >= 3 ...
                && sum(~isnan(isiPre)) > 4*isiSplineDf;   % enough events to fit spline
    if useSpline
        % y ~ 1 + spl(isiPre, df): intercept is the clean saccade response,
        % the spline soaks up ISI-driven timing structure.
        cfgDesign = struct('eventtypes', {{'saccade'}}, ...
            'formula', sprintf('y ~ 1 + spl(isiPre,%d)', isiSplineDf));
    else
        cfgDesign = struct('eventtypes', {{'saccade'}}, 'formula', 'y ~ 1');
    end
    EEG = uf_designmat(EEG, cfgDesign);
    EEG = uf_timeexpandDesignmat(EEG, struct('timelimits', ufWin));

    if useRescue
        % ---- hand-rolled ridge on the time-expanded design ----
        % Run uf_glmfit FIRST so every field uf_condense expects is present
        % and correctly shaped (colnames, times, param structure, etc.), then
        % OVERWRITE only beta_dc with the ridge solution. No glmnet/MEX needed.
        EEG = uf_glmfit(EEG);
        EEG = ridgeGlmfit(EEG, ridgeLambda);
    else
        EEG = uf_glmfit(EEG);
    end
    ufr = uf_condense(EEG);               % ufr.beta: chan x time x predictor
    if isempty(L.rerpT), L.rerpT = ufr.times(:)'; end

    % rERP (deconvolved evoked) per channel = intercept beta
    L.(nm).rerp  = cell(1,numel(chanList));
    L.(nm).rerpN = zeros(1,numel(chanList));
    for kc = 1:numel(chanList)
        ci = find(strcmp(lab, chanList{kc}), 1);   % CMR labels are the chanList
        if isempty(ci)
            % bipolar labels differ (e.g. B3-B4); map by the anchor contact
            ci = find(startsWith(lab, [chanList{kc} '-']), 1);
        end
        if isempty(ci), L.(nm).rerp{kc}=zeros(1,numel(ufr.times)); continue; end
        L.(nm).rerp{kc}  = squeeze(ufr.beta(ci,:,1))';   % 1 x time
        L.(nm).rerpN(kc) = 1;
    end

    % ---- overlap-corrected continuous signal for TFR ----
    % Reconstruct the modelled continuous signal from the fit, then form the
    % residual + this-event kernel so each epoch has OTHER events' evoked
    % overlap removed. uf_predictContinuous returns the modelled signal; the
    % corrected signal = raw - modelled_all + modelled_thisEventKernelOnly.
    % Practically: corrected = raw - (sum of all other events' modelled evoked).
    corr = overlapCorrectedContinuous(EEG, dat, sacSamp, fs, ufWin);

    % ---- TFR on corrected epochs (targets only), memory-safe sums ----
    L.(nm).powSum = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
    L.(nm).phSum  = repmat({zeros(numel(freqs),numel(tt))}, 1, numel(tfrChannels));
    L.(nm).tfrN   = zeros(1, numel(tfrChannels));
    for t = 1:numel(tfrChannels)
        ch = tfrChannels{t};
        ci = find(strcmp(lab, ch), 1);
        if isempty(ci), ci = find(startsWith(lab, [ch '-']), 1); end
        if isempty(ci), continue; end
        % compute on the PADDED window (full wavelet support at every point),
        % baseline on the padded grid, then CROP to the display window.
        [ps, phs, nn] = tfrEpochs(corr(ci,:), fs, sacSamp, winTfr, freqs, tfrCycles, baseMaskTfr);
        L.(nm).powSum{t} = ps(:, cropIdx);
        L.(nm).phSum{t}  = phs(:, cropIdx);
        L.(nm).tfrN(t)   = nn;
    end
end
end

%% ========================================================================
function EEG = ridgeGlmfit(EEG, lambdaMult)
% Ridge-regularized replacement for uf_glmfit, operating on Unfold's own
% time-expanded design matrix. Writes EEG.unfold.beta_dc exactly like
% uf_glmfit so uf_condense downstream is unchanged.
%
%   beta_dc = (X'X + lam*P) \ (X'Y)      solved per channel
%   P       = diag penalty, 1 on all columns EXCEPT intercept/DC columns (0)
%   lam     = lambdaMult * mean(diag(X'X))   -> scale-aware
%
% X'X is (P x P) with P = nPred*nTimeexpand, small (hundreds), so the solve
% is cheap even though Xdc is a long sparse matrix.

X = EEG.unfold.Xdc;                 % (time x P), sparse
Y = EEG.data.';                     % (time x chan)
P = size(X,2);

% capture the shape uf_glmfit already produced so we write back IDENTICALLY.
% uf_condense expects beta_dc as (chan x nBasis x nPred), then does
% beta_dc(ch,:,pred)*timebasis. We solve in the flat P-column space and
% reshape into this exact 3-D layout. P must equal nBasis*nPred.
betaRef = EEG.unfold.beta_dc;       % (chan x nBasis x nPred) from uf_glmfit
szRef   = size(betaRef);
nChan   = szRef(1);
if numel(szRef) < 3, szRef(3) = 1; end
nBasis  = szRef(2);
nPred   = szRef(3);
assert(nBasis*nPred == P, ...
    'ridgeGlmfit: P (%d) ~= nBasis*nPred (%d*%d). Design/beta shape mismatch.', ...
    P, nBasis, nPred);

XtX = X.' * X;                      % (P x P), sparse -> full below
XtX = full(XtX);
XtY = X.' * Y;                      % (P x chan)

% penalty diagonal: do not penalize the intercept's time-expanded columns.
% Unfold marks columns via colnames; the intercept block is the '(Intercept)'
% predictor. Fall back to "penalize all" if we cannot identify it.
penalize = true(P,1);
try
    cn = EEG.unfold.colnames;                 % 1 x P cellstr of expanded names
    isInt = contains(lower(cn), 'intercept'); % intercept columns
    penalize(isInt) = false;
catch
    % leave penalize all-true
end

lam = lambdaMult * mean(diag(XtX));
A   = XtX + lam * diag(double(penalize));
% symmetric positive-definite -> Cholesky; fall back to backslash
[Rc,pchol] = chol(A);
if pchol == 0
    betaFlat = Rc \ (Rc.' \ XtY);   % (P x chan)
else
    betaFlat = A \ XtY;
end
betaFlat = betaFlat.';              % (chan x P), P columns = beta_dc flattened

% Reshape our ridge solution (chan x P) into uf_glmfit's 3-D layout. Both come
% from the SAME Xdc column ordering, so MATLAB's column-major reshape lines them
% up. We verify this below rather than assume it.
betaRidge = reshape(betaFlat, nChan, nBasis, nPred);

% structural round-trip guard: reshape must be invertible & shape-correct
assert(isequal(size(betaRidge), size(betaRef)), ...
    'ridgeGlmfit: reshaped ridge beta shape ~= uf_glmfit beta shape.');

% numeric ordering check: confirm the flat->3D reshape lands betas in the same
% slots uf_glmfit used. We compare a lightly-stabilized direct solve against
% uf_glmfit's beta_dc. A tiny epsilon (relative to the mean diagonal) makes the
% solve well-posed even for the ill-conditioned near-periodic design, without
% materially changing values, so this check runs on real data instead of being
% skipped. A wrong reshape ordering makes relErr ~O(1) and errors out loudly.
epsChk = 1e-6 * mean(diag(XtX));
beta0  = reshape(((XtX + epsChk*eye(P)) \ XtY).', nChan, nBasis, nPred);
denom  = max(abs(betaRef(:)));
if denom > 0
    relErr = max(abs(beta0(:) - betaRef(:))) / denom;
    if relErr > 5e-2
        error(['ridgeGlmfit: reshaped solve disagrees with uf_glmfit ' ...
               '(rel err %.2g) -> beta_dc reshape ordering is wrong; ' ...
               'do NOT trust the rERP. Check basis-vs-pred column order.'], relErr);
    else
        fprintf('    [ridge] ordering check OK (rel err %.1e), lambda=%.3g\n', relErr, lam);
    end
end

EEG.unfold.beta_dc = betaRidge;
EEG.unfold.channel = 1:nChan;
end

%% ========================================================================
function corr = overlapCorrectedContinuous(EEG, raw, sacSamp, fs, ufWin)
% Remove neighbouring events' MODELLED evoked overlap from the continuous
% signal. Uses Unfold's own modelled prediction: predicted continuous = the
% design matrix times the betas. Subtract the full prediction, then add back
% each epoch's own kernel at epoch time. Since every event is the same
% intercept kernel here, "subtract all, add self" == "subtract all others".
%
% Implementation: build the modelled continuous signal via uf_predictContinuous
% if available; else reconstruct from EEG.unfold (Xdc * beta). Then for the TFR
% we want, at each event, the signal with only THAT event's kernel present:
%     corrected = raw - (modelledAll - selfKernel)
% We compute modelledAll once; selfKernel is added back inside tfrEpochs would
% double-book, so we bake "add self" into corr by adding the per-event kernel
% back at its latency. For intercept-only, selfKernel is identical for every
% event, so we add the condensed beta at each latency.
nCh = size(raw,1); nT = size(raw,2);

% modelled continuous (all events): try uf_predictContinuous, else Xdc*beta
modelledAll = [];
try
    P = uf_predictContinuous(EEG);          %#ok<NASGU>  % some Unfold builds
    if isfield(P,'data'), modelledAll = P.data; end
catch
    modelledAll = [];
end
if isempty(modelledAll)
    % reconstruct from the time-expanded design matrix and betas
    % EEG.unfold.Xdc : (time x P),  EEG.unfold.beta_dc : chan x nBasis x nPred
    % (P == nBasis*nPred). Flatten beta_dc back to (chan x P) in the SAME
    % column-major order Xdc uses, then modelled = Xdc * betaFlat'.
    Xdc  = EEG.unfold.Xdc;                   % sparse time x P
    bdc  = EEG.unfold.beta_dc;               % chan x nBasis x nPred (3-D)
    nChanB = size(bdc,1);
    bFlat  = reshape(bdc, nChanB, []);       % chan x P  (P columns match Xdc)
    modelledAll = (Xdc * bFlat.').';         % chan x time
end

% self kernel (condensed evoked beta) per channel, at epoch samples
ufr = uf_condense(EEG);                      % chan x time x 1
kern = squeeze(ufr.beta(:,:,1));             % chan x epochTime
kOff = round(ufWin(1)*fs);                   % first epoch sample offset (negative)

selfAdd = zeros(nCh, nT);
kLen = size(kern,2);
for j = 1:numel(sacSamp)
    a = sacSamp(j) + kOff;                   % epoch start sample in continuous
    idx = a:(a+kLen-1);
    ok  = idx>=1 & idx<=nT;
    selfAdd(:, idx(ok)) = selfAdd(:, idx(ok)) + kern(:, ok);
end

corr = raw - modelledAll + selfAdd;          % remove others' evoked overlap
end

%% ========================================================================
function [powSum, phSum, nTr] = tfrEpochs(sig, fs, sacSamp, win, tfrFreqs, nCyc, baseMask)
% Memory-safe Morlet TFR: SUM over trials of z-scored power (nFreq x nTime)
% and SUM of unit phasors (nFreq x nTime, complex), plus trial count. Matches
% the per-trial per-freq baseline z-scoring used in the main pipeline.
nF = numel(tfrFreqs); nTt = numel(win);
powSum = zeros(nF, nTt); phSum = complex(zeros(nF, nTt)); nTr = 0;
valid = sacSamp(sacSamp+win(1)>=1 & sacSamp+win(end)<=numel(sig));
for kf = 1:nF
    f0 = tfrFreqs(kf);
    wl = morletWavelet(f0, nCyc, fs);
    conv1 = conv(sig, wl, 'same');           % analytic-ish, complex
    ep = zeros(numel(valid), nTt);
     ph = complex(zeros(numel(valid), nTt));
    for j = 1:numel(valid)
        seg = conv1(valid(j)+win);
        ep(j,:) = abs(seg).^2;
        ph(j,:) = seg ./ abs(seg);
    end
    b  = mean(ep(:, baseMask), 2);
    sd = std(ep(:, baseMask), 0, 2); sd(sd==0)=1;
    z  = (ep - b) ./ sd;                     % per-trial z vs its own baseline
    powSum(kf,:) = sum(z, 1);
    phSum(kf,:)  = sum(ph, 1);
end
nTr = numel(valid);
end

function wl = morletWavelet(f0, nCyc, fs)
sigT = nCyc/(2*pi*f0);
t = -3*sigT:1/fs:3*sigT;
wl = exp(2i*pi*f0*t) .* exp(-t.^2/(2*sigT^2));
wl = wl / sum(abs(wl));
end

function yf = thetaFilter(y, fs, band)
% Zero-phase band-pass for the theta-filtered rERP trace. Uses fir1+filtfilt
% if the Signal Processing Toolbox is present; else a self-contained
% windowed-sinc FIR applied forward-and-backward (zero phase).
y = y(:)';
ord = round(3 * fs / band(1));          % ~3 cycles of the low edge
ord = min(ord, floor((numel(y)-1)/3));  % filtfilt needs length > 3*order
ord = max(ord, 4);
try
    b = fir1(ord, band/(fs/2), 'bandpass');
    yf = filtfilt(b, 1, y);
catch
    % manual windowed-sinc band-pass = LP(high) - LP(low), Hamming window
    n  = -ord:ord;
    lp = @(fc) sinc(2*fc/fs .* n) .* (2*fc/fs);
    h  = (lp(band(2)) - lp(band(1)));
    h  = h .* hamming(numel(n))';
    h  = h - mean(h);                   % zero DC
    yf = filtfiltManual(h, y);
end
end

function y2 = filtfiltManual(h, x)
% zero-phase: convolve, reverse, convolve, reverse. Reflect-pad to cut edge.
pad = numel(h);
xp  = [fliplr(x(1:min(pad,end))), x, fliplr(x(max(1,end-pad+1):end))];
f1  = conv(xp, h, 'same');
f2  = conv(fliplr(f1), h, 'same');
y2  = fliplr(f2);
y2  = y2(pad+1 : pad+numel(x));
end

%% ========================================================================
function plotResults(R, methods, chanList, tfrChannels, rerpT, tt, freqs, thetaBand, subID, poolTag, nSac, outDir)
% (a) rERP per target: broadband (top) + theta-filtered (bottom), CMR vs BIP
cols = struct('CMR',[0 0.45 0.74], 'BIP',[0.85 0.33 0.10], 'WM',[0.055 0.486 0.525]);
fsRerp = 1/median(diff(rerpT));                 % rERP sampling rate for filtering
for t = 1:numel(tfrChannels)
    ch = tfrChannels{t};
    kc = find(strcmp(chanList, ch),1);
    if isempty(kc), continue; end
    fh = figure('Color','w','Position',[100 100 760 560]);
    tl = tiledlayout(fh,2,1,'Padding','compact','TileSpacing','compact');

    % --- top: broadband deconvolved rERP ---
    axB = nexttile(tl); hold(axB,'on');
    hB = gobjects(1,numel(methods)); drewB = false(1,numel(methods));
    for m = 1:numel(methods)
        nm = methods{m};
        y = reshape(R.(nm).rerp{kc}, 1, []);
        if isempty(y) || all(y(:)==0), continue; end
        L = min(numel(rerpT), numel(y));
        hB(m) = plot(axB, rerpT(1:L), y(1:L), 'Color', cols.(nm), 'LineWidth', 1.3);
        drewB(m) = true;
    end
    xline(axB,0,'k:'); box(axB,'on');
    ylabel(axB,'deconvolved \muV'); title(axB,'broadband rERP');
    if any(drewB), legend(axB, hB(drewB), methods(drewB), 'Location','best'); end

    % --- bottom: theta-filtered (4-8 Hz) rERP, for honest cycle counting ---
    axT = nexttile(tl); hold(axT,'on');
    hT = gobjects(1,numel(methods)); drewT = false(1,numel(methods));
    for m = 1:numel(methods)
        nm = methods{m};
        y = reshape(R.(nm).rerp{kc}, 1, []);
        if isempty(y) || all(y(:)==0), continue; end
        L = min(numel(rerpT), numel(y));
        yf = thetaFilter(y(1:L), fsRerp, thetaBand);   % zero-phase bandpass
        hT(m) = plot(axT, rerpT(1:L), yf, 'Color', cols.(nm), 'LineWidth', 1.4);
        drewT(m) = true;
    end
    xline(axT,0,'k:'); yline(axT,0,'-','Color',[.7 .7 .7]); box(axT,'on');
    xlabel(axT,'time from saccade onset (s)');
    ylabel(axT,sprintf('%g-%g Hz filtered \\muV', thetaBand(1), thetaBand(2)));
    title(axT,'theta-filtered rERP (count phase-aligned cycles here)');
    if any(drewT), legend(axT, hT(drewT), methods(drewT), 'Location','best'); end

    title(tl, sprintf('%s %s - %s deconvolved rERP (N=%d)', subID, poolTag, ch, nSac), 'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_unfold_rerp_%s.png', subID, poolTag, safeName(ch))));
    close(fh);
end
% (b) corrected TFR power + ITPC per target
for t = 1:numel(tfrChannels)
    ch = tfrChannels{t};
    fh = figure('Color','w','Position',[100 100 1100 750]);
    tl = tiledlayout(fh,2,numel(methods),'Padding','compact','TileSpacing','compact');
    for m = 1:numel(methods)
        nm = methods{m};
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), R.(nm).pow{t});
        set(ax,'YDir','normal'); axis(ax,'tight'); title(ax, sprintf('%s - %s power', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:'); colorbar(ax);
    end
    for m = 1:numel(methods)
        nm = methods{m};
        ax = nexttile(tl); imagesc(ax, tt, 1:numel(freqs), R.(nm).itpc{t});
        set(ax,'YDir','normal'); axis(ax,'tight'); title(ax, sprintf('%s - %s ITPC', ch, nm));
        setFreqTicks(ax, freqs, thetaBand); xline(ax,0,'k:'); colorbar(ax);
    end
    title(tl, sprintf('%s %s - %s  (evoked-overlap-corrected, N=%d)', subID, poolTag, ch, nSac), 'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_unfold_tfr_%s.png', subID, poolTag, safeName(ch))));
    close(fh);
end
end

function setFreqTicks(ax, freqs, thetaBand)
% Frequency ticks that adapt to whatever floor/ceiling this run used.
% A fixed tick list breaks when a requested tick sits outside the actual
% freqs range: 'extrap' clamps it to the edge index, producing a repeated
% (non-increasing) YTick vector, which set() rejects. Fix: keep only ticks
% inside the range, then drop duplicate indices.
cand = [1 2 4 8 15 20];
cand = cand(cand >= min(freqs) & cand <= max(freqs));
if isempty(cand)
    ylabel(ax,'frequency (Hz)'); xlabel(ax,'time from saccade onset (s)'); return;
end
yl = interp1(freqs, 1:numel(freqs), cand, 'nearest', 'extrap');
[yl, keep] = unique(yl, 'stable');          % collapse ticks landing on one bin
cand = cand(keep);
[yl, ord] = sort(yl);                        % set() requires increasing values
cand = cand(ord);
lbl = arrayfun(@(v) num2str(v), cand, 'UniformOutput', false);
set(ax, 'YTick', yl, 'YTickLabel', lbl);
ylabel(ax,'frequency (Hz)');
for b = thetaBand
    yb = interp1(freqs, 1:numel(freqs), b, 'nearest','extrap');
    yline(ax, yb, '--', 'Color',[.4 .4 .4]);
end
xlabel(ax,'time from saccade onset (s)');
end

function s = safeName(ch), s = strrep(ch,'''','_'); end

%% ---- helpers copied from the main pipeline (keep identical) -------------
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

function exportFig(fh,png)
try, exportgraphics(fh,png,'Resolution',150); catch, print(fh,png,'-dpng'); end
end

function EEG = makeEEG()
% Minimal EEGLAB-compatible struct, built by hand so we do not depend on
% EEGLAB core (Unfold bundles only a PARTIAL EEGLAB: eeg_emptyset exists but
% eeg_checkset does not). Fields are the ones Unfold's uf_* functions read.
EEG = struct('setname','unfold', 'filename','', 'filepath','', ...
    'srate',[], 'data',[], 'nbchan',0, 'pnts',0, 'trials',1, ...
    'xmin',0, 'xmax',0, 'times',[], 'chanlocs',struct('labels',{}), ...
    'event',struct('latency',{},'type',{}), 'urevent',struct('latency',{},'type',{}), ...
    'icawinv',[], 'icaweights',[], 'icasphere',[], 'icaact',[], ...
    'epoch',[], 'reject',struct(), 'stats',struct(), 'etc',struct());
end

%% ========================================================================
function chans = mtlTargetsFromCensus(subID, censusFile, dropGroups)
%MTLTARGETSFROMCENSUS  TFR/theta target channels for one subject from the
%   exportMTLContacts census (…_contacts.csv), excluding the given census
%   groups (e.g. {'FUS'}). Returns EDF-style labels with zero-padding stripped
%   (B'01 -> B'1, A01 -> A1) so they match the re-referenced iEEG labels.
assert(exist(censusFile,'file')==2, ...
    ['MTL census not found:\n  %s\nRun exportMTLContacts / run_mtl_census first, ' ...
     'or set tfrChannels explicitly.'], censusFile);
T = readtable(censusFile, 'TextType','string');
need = {'subject','contact','group'};
assert(all(ismember(need, T.Properties.VariableNames)), ...
    'Census %s is missing a needed column (subject/contact/group).', censusFile);
subj = string(T.subject);
% match this subject; census folder names may carry a trailing _N (e.g. NY703_2)
isSub = subj==string(subID) | startsWith(subj, string(subID)+"_");
keep  = isSub & ~ismember(string(T.group), string(dropGroups));
labs  = string(T.contact(keep));
labs  = regexprep(labs, '(?<=\D)0+(?=\d)', '');    % B'01 -> B'1, A01 -> A1
chans = cellstr(unique(labs, 'stable'));
end

