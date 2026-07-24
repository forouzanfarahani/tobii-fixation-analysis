%% HGA at the FIRST FIXATION AFTER A SCENE CUT: face vs non-face
%
%  WHY THIS DESIGN
%  Two problems with contrasting all fixations:
%
%  1. In close-up scenes the whole screen is a face, so "non-face" fixations
%     are whatever few pixels are not face. The two conditions then differ in
%     eccentricity, surrounding content, and scene type, not just in whether
%     a face was foveated.
%
%  2. Fixations on faces cluster in time, so the previous fixation was often
%     also on a face and its response contaminates the baseline. Modelling
%     the previous fixation (prevIsFace) did not resolve this.
%
%  Taking only the FIRST fixation after a scene cut addresses both. The cut
%  is a genuine stimulus onset, the closest thing a movie has to the discrete
%  presentations used in the studies that established amygdala face
%  responses. It also breaks the carry-over chain: the preceding fixation was
%  in a different scene.
%
%  THE CUT IS A SELECTION CRITERION, NOT AN EVENT.
%  This script is fixation-locked. Cuts are used only to choose which
%  fixations enter the analysis. Nothing here is locked to or modelled on the
%  cut itself.
%
%  ############ THE N PROBLEM, READ THIS FIRST ############
%  There are 132 cuts across NY961 block 2 movies 1-3. After filtering to
%  hard cuts with adequate shot duration, expect roughly 30 face and 55
%  non-face trials. That is FEWER than the all-fixation analysis on movie 2
%  alone.
%
%  So: better trials, far fewer of them. This script uses simple epoching
%  rather than deconvolution, because deconvolution needs trials this design
%  does not have, and because the cut already breaks the overlap chain that
%  deconvolution existed to handle.
%
%  This is the analysis to scale ACROSS SUBJECTS. Many subjects have movies
%  2 and 3 labelled; ~130 cuts per subject becomes properly powered. Within
%  one subject it is a preview.
%  ########################################################
%
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  epochHGA, selectContactsByAnatomy, matchRerefLabels.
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
fixDir   = 'D:\Data\eyetracking_data\sac_fix';      % _fix.mat, has saccades
cutDir   = 'D:\Data\Scene Cuts';   % updated_block_<B>_movie_<M>.csv
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_cutfix';

%% Settings -----------------------------------------------------------------
subID       = 'NY946';
block       = 2;
movies      = [1 2 3 4 5];
referencing = 'bipolar';
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT'};
anatPctThr     = 60;
anatRequireTop = true;
anatHemi       = 'both';

% --- CUT FILTERS ----------------------------------------------------------
% Each filter buys cleaner trials and costs N. The script prints the full
% funnel so you can see exactly what each one removed before interpreting
% anything. Observed counts for NY961 b2 movies 1-3:
%     all cuts              132
%     hard cuts only        106
%     + shot >= 1.0 s        87
%     + scene change only    35   <- probably too few
cutTypes = {'cut','zoom in','zoom out'};          % {} = accept all. Fades and zooms are not
                                  % instantaneous onsets, so 'cut' only is the
                                  % principled choice.
sceneCatOnly  = {'continuity cut'};               % {'scene change'} restricts to full scene
                                  % changes (a bigger perceptual reset than a
                                  % continuity cut within one scene). Costs
                                  % ~60% of the remaining trials. Empty =
                                  % keep both categories.
minShotDur    = 1.0;              % s. A shot shorter than this may end before
                                  % the fixation does.
dropFirstShot = true;             % start_time == 0 is the movie onset, not a
                                  % cut. Exclude it.

% --- CUT -> SACCADE -> FIXATION -------------------------------------------
% The event of interest is the fixation the eyes make IN RESPONSE to the cut,
% so the chain is followed explicitly rather than assumed:
%   1. find the first saccade starting minSacLatency..maxSacLatency after the cut
%   2. take the fixation that saccade lands in
%   3. that fixation is the trial
%
% Selecting "the first fixation in a window after the cut" (the earlier
% approach) does not guarantee a saccade happened in between, nor that only
% one did. A fixation reached by two saccades is not a first encounter with
% the new scene.
minSacLatency = 0.08;   % s. Saccades starting sooner than this were
                        % programmed BEFORE the cut. 80 ms is below typical
                        % visually-driven saccade latency (150-250 ms) but
                        % above express-saccade range, so it is a permissive
                        % floor rather than a strong assumption.
maxSacLatency = 1.00;   % s. Later than this and the saccade is unlikely to
                        % be a response to the cut.
maxSacToFix   = 0.20;   % s. Maximum gap from saccade onset to the fixation
                        % it lands in. A saccade plus its landing fixation
                        % should be tens of ms apart; a longer gap means the
                        % pairing is wrong (blink, dropped fixation).
requireSingleSaccade = false;  % true = keep only trials where exactly ONE
                        % saccade occurred between the cut and the fixation.
                        % Stricter (a genuine first look) but costs trials.
                        % The multi-saccade count is reported either way, so
                        % run with false first to see the cost.

% --- epoching -------------------------------------------------------------
epochWin    = [-0.5 1.2];
baseWin     = [-0.5 -0.2];   % NOTE: with cut-selected trials this window
                              % falls near the cut itself, so it is not a
                              % neutral pre-stimulus period. It is a COMMON
                              % reference across both conditions, which is
                              % what the contrast needs, but do not read the
                              % absolute level as meaningful.

% --- HGA ------------------------------------------------------------------
hgaFreqs  = 70:10:150;   
filterDur = 0.15;        
bandNorm    = 'logz';

% --- fixation labels ------------------------------------------------------
ambiguousMode  = 'face';
requireInMovie = true;
fixationOnsetShiftEyeSamples = 3;
eyeTrackerFsHz               = 120;

% --- stats ----------------------------------------------------------------
nPerm        = 1000;
clusterAlpha = 0.05;
minTrials    = 10;

if ~exist(outDir,'dir'), mkdir(outDir); end
assert(maxSacLatency <= minShotDur, ...
    ['maxSacLatency (%.2f s) must be <= minShotDur (%.2f s), or two nearby ' ...
     'cuts can compete for the same saccade.'], maxSacLatency, minShotDur);
taskDir   = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
coordFile = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

%% ==========================================================================
%  Per movie: HGA + cut-selected fixations
%  =========================================================================
FACE = []; NONF = [];        % pooled epochs, filled per channel later
MV   = struct('movieNum',{},'hga',{},'faceIdx',{},'nonIdx',{}, ...
              'faceLat',{},'nonLat',{},'faceSacLat',{},'nonSacLat',{}, ...
              'faceNSac',{},'nonNSac',{},'faceScat',{},'nonScat',{}, ...
              'fs',{},'channels',{},'anatT',{},'srcLab',{},'keepIdx',{});
funnel = struct('movie',{},'allCuts',{},'typeOK',{},'durOK',{},'sceneOK',{}, ...
                'withFix',{},'nFace',{},'nNon',{});

for mi = 1:numel(movies)
    movieNum = movies(mi);
    fprintf('\n===== movie %d =====\n', movieNum);

    [startSec, endSec, mInfo] = loadMovieWindow(timesDir, subID, block, movieNum);
    fprintf('window [%.1f, %.1f] s (%.1f s)\n', startSec, endSec, mInfo.durationSec);

    edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
    % edfPath = fullfile(taskDir, edfName);
    edfPath = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning\NY946\tasks\NY946_FilmFest_BLOCK1-ECoG\NY946_FilmFest_Block1&2.EDF';
    % if exist(edfPath,'file') ~= 2
    %     hits = dir(fullfile(taskDir, '**', edfName));
    %     if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
    %     assert(~isempty(hits), 'EDF not found: %s', edfName);
    %     edfPath = fullfile(hits(1).folder, hits(1).name);
    % end

    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
    fs = D.fs;
    [data, labels] = ieeg_reref(D.data, D.labels, referencing);

    [wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
        'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
        'Hemisphere', anatHemi, 'Verbose', false);
    [keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
    assert(~isempty(channels), 'No channels matched.');

    % ---- HGA per channel ----
    nCh = numel(channels);
    HGA = nan(nCh, size(data,2));
    for kc = 1:nCh
        sig = data(keepIdx(kc), :);
        if all(~isfinite(sig)), continue; end
        HGA(kc,:) = computeHGA(sig, fs, 'freqs', hgaFreqs, ...
            'filterDur', filterDur, 'bandNorm', bandNorm);
    end

    % ---- scene cuts ----
    cutFile = fullfile(cutDir, sprintf('updated_block_%d_movie_%d.csv', block, movieNum));
    assert(exist(cutFile,'file')==2, 'cut file not found: %s', cutFile);
    C = readtable(cutFile);

    cutT   = double(C.start_time);
    shotD  = double(C.shot_duration);
    ctype  = lower(strtrim(getCol(C, 'cut_type')));
    scat   = lower(strtrim(getCol(C, 'scene_category')));

    nAll = numel(cutT);
    keepC = true(nAll,1);
    if dropFirstShot, keepC = keepC & cutT > 0; end
    nType = sum(keepC);
    if ~isempty(cutTypes)
        keepC = keepC & ismember(ctype, lower(cutTypes));
    end
    nTypeOK = sum(keepC);
    keepC = keepC & shotD >= minShotDur;
    nDurOK = sum(keepC);
    if ~isempty(sceneCatOnly)
        keepC = keepC & ismember(scat, lower(sceneCatOnly));
    end
    nSceneOK = sum(keepC);

    % Keep cutT unfiltered here; the sorted, filtered subset is built below
    % together with its scene_category so the two stay aligned.
    fprintf('cuts: %d total -> %d after type -> %d after duration -> %d final\n', ...
        nAll, nTypeOK, nDurOK, nSceneOK);

    % ---- fixation events from _face.csv ----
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

    % onset_s is seconds from movie onset, the SAME clock as the cut file's
    % start_time. Verified: cut files span 0 to the movie duration.
    fixT     = double(F.onset_s);
    fixUs    = double(F.start_tobii_us);

    % ---- saccades from _fix.mat, on the same movie clock -----------------
    % The event of interest is the fixation the eyes make IN RESPONSE to the
    % cut. That means: cut -> saccade -> fixation. Selecting the first
    % fixation in a time window after the cut does not guarantee a saccade
    % happened in between, nor that only one did.
    fixFile = fullfile(fixDir, [faceStem '_fix.mat']);
    assert(exist(fixFile,'file')==2, '_fix.mat not found: %s', fixFile);
    Sfx = load(fixFile);
    assert(isfield(Sfx,'events'), 'no events table in %s', fixFile);
    EV   = Sfx.events;
    evTy = string(EV.type);
    sacUs = double(EV.start_tobii_us(evTy == "saccade"));
    sacUs = sort(sacUs);

    % Same Tobii-to-movie-seconds mapping the fixations use, derived from
    % the face table so both event streams sit on one clock.
    us2movie = @(u) (u - median(fixUs - fixT*1e6)) / 1e6;
    sacT = us2movie(sacUs);

    % ---- cut -> saccade -> fixation --------------------------------------
    latPerFix   = nan(height(F),1);   % cut-to-FIXATION latency
    sacLatPerFix= nan(height(F),1);   % cut-to-SACCADE latency
    nSacPerFix  = nan(height(F),1);   % saccades between cut and that fixation
    scatPerFix  = repmat({''}, height(F), 1);
    [cutTsorted, cutOrd] = sort(cutT(keepC));
    scatKept   = scat(keepC);
    scatSorted = scatKept(cutOrd);

    nNoSac = 0; nNoFix = 0; nMultiSac = 0;
    for c = 1:numel(cutTsorted)
        ct = cutTsorted(c);

        % 1) first saccade starting at least minSacLatency after the cut.
        %    The floor excludes saccades already programmed before the cut.
        s = find(sacT >= ct + minSacLatency & sacT <= ct + maxSacLatency, 1, 'first');
        if isempty(s), nNoSac = nNoSac + 1; continue; end
        st = sacT(s);

        % 2) first fixation starting after that saccade.
        q = find(keepF & fixT > st, 1, 'first');
        if isempty(q), nNoFix = nNoFix + 1; continue; end

        % Guard: the fixation must follow this saccade closely. A long gap
        % means the pairing is wrong (a blink, a dropped fixation, or the
        % saccade belongs to a different sequence).
        if fixT(q) - st > maxSacToFix, nNoFix = nNoFix + 1; continue; end

        % Guard: no OTHER saccade may intervene between this saccade and the
        % fixation, or the fixation is not the landing point of this saccade.
        if any(sacT > st & sacT < fixT(q)), nNoFix = nNoFix + 1; continue; end

        % how many saccades occurred between the cut and this fixation
        nS = sum(sacT >= ct & sacT < fixT(q));
        if nS > 1, nMultiSac = nMultiSac + 1; end
        if requireSingleSaccade && nS > 1, continue; end

        thisLat = fixT(q) - ct;
        if isnan(latPerFix(q)) || thisLat < latPerFix(q)
            latPerFix(q)    = thisLat;
            sacLatPerFix(q) = st - ct;
            nSacPerFix(q)   = nS;
            scatPerFix{q}   = scatSorted{c};
        end
    end
    selIdx = find(~isnan(latPerFix));
    fprintf(['cuts -> saccade -> fixation: %d of %d cuts used\n' ...
             '  (no saccade in window: %d, no valid following fixation: %d, ' ...
             'multi-saccade: %d)\n'], ...
        numel(selIdx), numel(cutTsorted), nNoSac, nNoFix, nMultiSac);
    fprintf('  median cut->saccade %.0f ms, saccade->fixation %.0f ms, cut->fixation %.0f ms\n', ...
        1000*median(sacLatPerFix(selIdx)), ...
        1000*median(latPerFix(selIdx) - sacLatPerFix(selIdx)), ...
        1000*median(latPerFix(selIdx)));

    % ---- to EDF samples ----
    tStartUs     = double(F.start_tobii_us);
    onsetTobiiUs = median(tStartUs - F.onset_s*1e6);
    edfSec = tobiiToEDF(tStartUs, startSec, onsetTobiiUs, fs);
    locIdx = round((edfSec - D.t(1)) * fs) + 1;
    locIdx = locIdx + round(fixationOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));

    isSel = false(height(F),1); isSel(selIdx) = true;
    faceSel = isSel &  onFace;
    nonSel  = isSel & ~onFace;

    fprintf('selected: %d on-face, %d non-face\n', sum(faceSel), sum(nonSel));

    funnel(end+1) = struct('movie',movieNum,'allCuts',nAll,'typeOK',nTypeOK, ...
        'durOK',nDurOK,'sceneOK',nSceneOK,'withFix',numel(selIdx), ...
        'nFace',sum(faceSel),'nNon',sum(nonSel)); %#ok<SAGROW>

    MV(end+1) = struct('movieNum',movieNum,'hga',HGA, ...
        'faceIdx',locIdx(faceSel),'nonIdx',locIdx(nonSel), ...
        'faceLat',latPerFix(faceSel),'nonLat',latPerFix(nonSel), ...
        'faceSacLat',sacLatPerFix(faceSel),'nonSacLat',sacLatPerFix(nonSel), ...
        'faceNSac',nSacPerFix(faceSel),'nonNSac',nSacPerFix(nonSel), ...
        'faceScat',{scatPerFix(faceSel)},'nonScat',{scatPerFix(nonSel)}, ...
        'fs',fs,'channels',{channels},'anatT',anatT,'srcLab',{srcLab}, ...
        'keepIdx',keepIdx); %#ok<SAGROW>
end

fs       = MV(1).fs;
channels = MV(1).channels;
anatT    = MV(1).anatT;
srcLab   = MV(1).srcLab;

%% Funnel report ------------------------------------------------------------
fprintf('\n===================== TRIAL FUNNEL =====================\n');
fprintf('%-6s %7s %7s %7s %8s %8s %6s %6s\n', ...
    'movie','cuts','type','dur','scene','w/ fix','face','non');
for i = 1:numel(funnel)
    f = funnel(i);
    fprintf('%-6d %7d %7d %7d %8d %8d %6d %6d\n', ...
        f.movie, f.allCuts, f.typeOK, f.durOK, f.sceneOK, f.withFix, f.nFace, f.nNon);
end
nFaceTot = sum([funnel.nFace]); nNonTot = sum([funnel.nNon]);
fprintf('%-6s %7d %7d %7d %8d %8d %6d %6d\n', 'TOTAL', ...
    sum([funnel.allCuts]), sum([funnel.typeOK]), sum([funnel.durOK]), ...
    sum([funnel.sceneOK]), sum([funnel.withFix]), nFaceTot, nNonTot);
fprintf('========================================================\n');
if nFaceTot < 30
    warning(['Only %d on-face trials. This is a preview, not a test. ' ...
             'Loosen the cut filters or pool across subjects.'], nFaceTot);
end

%% ==========================================================================
%  CONFOUND CHECK: does cut-to-fixation latency differ by condition?
%  =========================================================================
%  WHY THIS MATTERS
%  Every trial here follows a scene cut, and the amygdala (among other
%  regions) responds to novelty regardless of content. A pure novelty
%  response is common to both conditions and should subtract out of the
%  contrast.
%
%  It only subtracts out if it is ALIGNED the same way in both conditions.
%  These epochs are locked to FIXATION onset, but the novelty response is
%  locked to the CUT. The offset between them is the cut-to-fixation
%  latency. If faces draw the eyes faster than non-faces, the cut response
%  sits at a different position within the epoch in each condition and does
%  NOT cancel.
%
%  A latency difference also predicts exactly the pattern seen in some
%  panels: a cluster sitting BEFORE t=0, which is where a cut-locked
%  response would land when you epoch to a fixation that followed it.
%
%  HOW TO READ IT
%    latencies similar        -> the cut response is aligned comparably in
%                                both conditions; a post-fixation difference
%                                is more likely to be about the fixation
%    latencies clearly differ -> the contrast is partly a cut-alignment
%                                difference. Narrow maxSacLatency, or match
%                                trials on latency, before interpreting.
faceLat = cat(1, MV.faceLat);
nonLat  = cat(1, MV.nonLat);
faceSacLat = cat(1, MV.faceSacLat);
nonSacLat  = cat(1, MV.nonSacLat);
faceNSac   = cat(1, MV.faceNSac);
nonNSac    = cat(1, MV.nonNSac);
faceLat = faceLat(isfinite(faceLat));
nonLat  = nonLat(isfinite(nonLat));

pct = @(x,p) interp1(linspace(0,100,numel(x)), sort(x(:))', p, 'linear', 'extrap');
fprintf('\n========== CUT -> SACCADE -> FIXATION TIMING ==========\n');
fprintf('%-22s %8s %8s\n', 'interval', 'face', 'non-face');
fprintf('%-22s %8.0f %8.0f   ms\n', 'cut -> saccade', ...
    1000*median(faceSacLat,'omitnan'), 1000*median(nonSacLat,'omitnan'));
fprintf('%-22s %8.0f %8.0f   ms\n', 'saccade -> fixation', ...
    1000*median(faceLat - faceSacLat,'omitnan'), ...
    1000*median(nonLat  - nonSacLat,'omitnan'));
fprintf('%-22s %8.0f %8.0f   ms\n', 'cut -> fixation', ...
    1000*median(faceLat), 1000*median(nonLat));
fprintf('%-22s %8.1f %8.1f\n', 'saccades cut->fix', ...
    median(faceNSac,'omitnan'), median(nonNSac,'omitnan'));
fprintf('%-22s %7.0f%% %7.0f%%\n', 'single-saccade trials', ...
    100*mean(faceNSac == 1), 100*mean(nonNSac == 1));

fprintf('\n---- cut-to-fixation latency, the alignment confound ----\n');
fprintf('%-10s %5s %8s %8s %8s %8s\n', 'cond','n','median','mean','p25','p75');
fprintf('%-10s %5d %8.0f %8.0f %8.0f %8.0f\n', 'on-face', numel(faceLat), ...
    1000*median(faceLat), 1000*mean(faceLat), ...
    1000*pct(faceLat,25), 1000*pct(faceLat,75));
fprintf('%-10s %5d %8.0f %8.0f %8.0f %8.0f\n', 'non-face', numel(nonLat), ...
    1000*median(nonLat), 1000*mean(nonLat), ...
    1000*pct(nonLat,25), 1000*pct(nonLat,75));
dMed = 1000*(median(faceLat) - median(nonLat));
fprintf('  median difference: %+.0f ms (face minus non-face)\n', dMed);

% Rank-sum where available; fall back to a permutation test on the median
% difference so the check works without the Statistics Toolbox.
pLat = NaN;
if exist('ranksum','file') == 2
    try, pLat = ranksum(faceLat, nonLat); catch, end
end
if isnan(pLat)
    allL = [faceLat; nonLat]; nA = numel(faceLat);
    obs = abs(median(faceLat) - median(nonLat));
    nullD = zeros(5000,1);
    for b = 1:5000
        p = randperm(numel(allL));
        nullD(b) = abs(median(allL(p(1:nA))) - median(allL(p(nA+1:end))));
    end
    pLat = (sum(nullD >= obs) + 1) / 5001;
    fprintf('  permutation p = %.3f (5000 shuffles)\n', pLat);
else
    fprintf('  rank-sum p = %.3f\n', pLat);
end

if pLat < 0.05
    warning(['Cut-to-fixation latency DIFFERS by condition (p=%.3f, %+.0f ms). ' ...
             'The cut-evoked response is aligned differently in the two ' ...
             'conditions and will not fully cancel. Treat the contrast with ' ...
             'caution, especially any cluster near or before t=0.'], pLat, dMed);
else
    fprintf(['  No clear latency difference. The cut response should be\n' ...
             '  comparably aligned in both conditions.\n']);
    fprintf(['  CAUTION: at n~50 per condition this test detects shifts of\n' ...
             '  roughly 60 ms and up. A smaller but real offset would pass\n' ...
             '  unnoticed, so this is reassurance, not proof.\n']);
end

% Scene category balance: a scene change is a bigger novelty event than a
% continuity cut, so an imbalance is a second route to a novelty confound.
fsc = cat(1, MV.faceScat); nsc = cat(1, MV.nonScat);
cats = unique([fsc; nsc]); cats = cats(~cellfun(@isempty, cats));
if numel(cats) > 1
    fprintf('\n  scene_category balance:\n');
    for k = 1:numel(cats)
        fF = mean(strcmp(fsc, cats{k})); fN = mean(strcmp(nsc, cats{k}));
        fprintf('    %-18s face %.0f%%  non-face %.0f%%\n', cats{k}, 100*fF, 100*fN);
    end
    fprintf(['    An imbalance here means the conditions differ in how big a\n' ...
             '    novelty event preceded them, independent of face content.\n']);
end
fprintf('==========================================================\n');

% Latency distributions, so a difference in SHAPE is visible even when the
% medians match.
figure('Color','w','Position',[100 100 560 340]);
edges = linspace(0, max([faceLat; nonLat]), 16);
histogram(faceLat, edges, 'FaceColor',[0.80 0.20 0.20], 'FaceAlpha',0.45, ...
    'Normalization','probability'); hold on
histogram(nonLat, edges, 'FaceColor',[0.20 0.40 0.75], 'FaceAlpha',0.45, ...
    'Normalization','probability');
xline(median(faceLat), '-', 'Color',[0.80 0.20 0.20], 'LineWidth',1.5);
xline(median(nonLat),  '-', 'Color',[0.20 0.40 0.75], 'LineWidth',1.5);
legend({'on-face','non-face'}, 'Location','best');
xlabel('cut-to-fixation latency (s)'); ylabel('proportion of trials');
title(sprintf('%s b%d - cut-to-fixation latency (p=%.3f)', subID, block, pLat));
grid on
latPng = fullfile(outDir, sprintf('%s_b%d_m%s_cutfix_latency.png', ...
    subID, block, strjoin(string(movies),'-')));
try, exportgraphics(gcf, latPng, 'Resolution',150); catch, print(gcf, latPng, '-dpng'); end
fprintf('Latency figure -> %s\n', latPng);

%% Epoch window -------------------------------------------------------------
win = round(epochWin(1)*fs) : round(epochWin(2)*fs);
tt  = win / fs;
baseMask = tt >= baseWin(1) & tt <= baseWin(2);
assert(any(baseMask), 'baseWin does not overlap epochWin.');

%% Per-channel, pooling epochs across movies --------------------------------
% Movies are pooled at the EPOCH level, not by averaging per-movie results:
% at these counts a per-movie fit would be too noisy to average sensibly.
% Each movie contributes its own pooled baseline so between-movie level
% differences do not leak into the contrast.
results = struct('channel',{},'anatStr',{},'tt',{},'faceMean',{},'faceSem',{}, ...
    'nonMean',{},'nonSem',{},'diff',{},'clusters',{},'nFace',{},'nNon',{});

for kc = 1:numel(channels)
    faceAll = []; nonAll = [];
    for mi = 1:numel(MV)
        hga = MV(mi).hga(kc,:);
        if all(~isfinite(hga)), continue; end
        [fE, nE] = epochHGA(hga, MV(mi).faceIdx, MV(mi).nonIdx, win, baseMask, 'pooled');
        faceAll = [faceAll; fE];  %#ok<AGROW>
        nonAll  = [nonAll;  nE];  %#ok<AGROW>
    end

    if size(faceAll,1) < minTrials || size(nonAll,1) < minTrials
        warning('Channel "%s": too few epochs (face=%d, non=%d) - skipping', ...
            channels{kc}, size(faceAll,1), size(nonAll,1));
        continue
    end

    ar = anatT(ismember(anatT.label, srcLab{kc}), :);
    if isempty(ar), anatStr = '';
    else
        anatStr = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    faceMean = mean(faceAll,1); faceSem = std(faceAll,0,1)/sqrt(size(faceAll,1));
    nonMean  = mean(nonAll,1);  nonSem  = std(nonAll,0,1)/sqrt(size(nonAll,1));
    dff = faceMean - nonMean;

    cl = clusterPermTest(faceAll, nonAll, nPerm, clusterAlpha);
    nSig = sum([cl.p] < 0.05);
    fprintf('%-10s face n=%d, non n=%d - %d significant cluster(s)\n', ...
        channels{kc}, size(faceAll,1), size(nonAll,1), nSig);

    results(end+1) = struct('channel',channels{kc},'anatStr',anatStr,'tt',tt, ...
        'faceMean',faceMean,'faceSem',faceSem,'nonMean',nonMean,'nonSem',nonSem, ...
        'diff',dff,'clusters',cl,'nFace',size(faceAll,1),'nNon',size(nonAll,1)); %#ok<SAGROW>
end

assert(~isempty(results), 'No channel produced a usable contrast.');

%% Figure -------------------------------------------------------------------
nCh = numel(results); nCol = 3; nRow = ceil(nCh/nCol);
figure('Color','w','Position',[40 40 470*nCol 320*nRow]);
tl = tiledlayout(nRow, nCol, 'TileSpacing','compact','Padding','compact');
for i = 1:nCh
    ax = nexttile(tl); hold(ax,'on');
    r = results(i);
    shadedBand(ax, r.tt, r.faceMean, r.faceSem, [0.80 0.20 0.20]);
    shadedBand(ax, r.tt, r.nonMean,  r.nonSem,  [0.20 0.40 0.75]);
    hf = plot(ax, r.tt, r.faceMean, 'Color',[0.80 0.20 0.20], 'LineWidth',1.6);
    hn = plot(ax, r.tt, r.nonMean,  'Color',[0.20 0.40 0.75], 'LineWidth',1.6);
    yl = ylim(ax);
    for k = 1:numel(r.clusters)
        if r.clusters(k).p < 0.05
            rr = r.clusters(k).range; xr = r.tt(rr(1):rr(2));
            patch(ax, [xr fliplr(xr)], ...
                [repmat(yl(1),1,numel(xr)) repmat(yl(2),1,numel(xr))], ...
                [1 0.85 0.2], 'FaceAlpha',0.3, 'EdgeColor','none', ...
                'HandleVisibility','off');
        end
    end
    xline(ax,0,'k--'); yline(ax,0,'-','Color',[.8 .8 .8]);
    grid(ax,'on');
    title(ax, sprintf('%s  (n=%d/%d)', r.channel, r.nFace, r.nNon), 'Interpreter','none');
    if i == 1, legend(ax, [hf hn], {'on-face','non-face'}, 'Location','best','FontSize',7); end
end
xlabel(tl, 'time from fixation onset (s)');
ylabel(tl, 'HGA (z, pooled baseline)');
title(tl, {sprintf('%s b%d movies %s - FIRST FIXATION AFTER A CUT, %s', ...
        subID, block, mat2str(movies), referencing), ...
        sprintf('cuts: %s | shot>=%.1fs | sac %.0f-%.0f ms after cut | n_{face}=%d n_{non}=%d', ...
        ternaryStr(isempty(cutTypes),'all',strjoin(cutTypes,',')), minShotDur, ...
        1000*minSacLatency, 1000*maxSacLatency, nFaceTot, nNonTot)}, ...
    'Interpreter','tex');

stem = sprintf('%s_b%d_m%s_cutfix_face', subID, block, strjoin(string(movies),'-'));
png = fullfile(outDir, [stem '.png']);
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
fprintf('Figure -> %s\n', png);

save(fullfile(outDir, [stem '.mat']), 'results','funnel','channels','anatT', ...
    'faceLat','nonLat','pLat','fsc','nsc', ...
    'srcLab','referencing','movies','cutTypes','sceneCatOnly','minShotDur', ...
    'minSacLatency','maxSacLatency','maxSacToFix','requireSingleSaccade', ...
    'faceSacLat','nonSacLat','faceNSac','nonNSac','epochWin','baseWin', ...
    'hgaFreqs','filterDur','bandNorm','ambiguousMode','nFaceTot','nNonTot');
fprintf('Saved -> %s\n', fullfile(outDir, [stem '.mat']));

%% ======================= local functions ================================
function v = getCol(T, name)
% Return a cellstr column, or empty strings if the column is absent.
if ismember(name, T.Properties.VariableNames)
    c = T.(name);
    if isnumeric(c), v = repmat({''}, height(T), 1);
    else, v = cellstr(string(c)); end
else
    v = repmat({''}, height(T), 1);
end
end

function cl = clusterPermTest(A, B, nPerm, alpha)
nA = size(A,1); nB = size(B,1); allD = [A; B];
tThr = tinv(1 - alpha/2, nA + nB - 2);
obs  = findClusters(twoSampleT(A, B), tThr);
if isempty(obs), cl = struct('range',{},'mass',{},'p',{}); return; end
nullMax = zeros(nPerm,1);
for pI = 1:nPerm
    idx = randperm(nA + nB);
    c = findClusters(twoSampleT(allD(idx(1:nA),:), allD(idx(nA+1:end),:)), tThr);
    if isempty(c), nullMax(pI) = 0; else, nullMax(pI) = max(abs([c.mass])); end
end
cl = obs;
for i = 1:numel(cl)
    cl(i).p = (sum(nullMax >= abs(cl(i).mass)) + 1) / (nPerm + 1);
end
end

function t = twoSampleT(A, B)
mA = mean(A,1); mB = mean(B,1);
sp = sqrt(var(A,0,1)/size(A,1) + var(B,0,1)/size(B,1));
t = (mA - mB) ./ sp; t(sp==0) = 0;
end

function c = findClusters(t, thr)
supra = abs(t) > thr; c = struct('range',{},'mass',{},'p',{});
i = 1; n = numel(t);
while i <= n
    if supra(i)
        j = i; while j <= n && supra(j), j = j + 1; end
        c(end+1) = struct('range',[i j-1],'mass',sum(t(i:j-1)),'p',NaN); %#ok<AGROW>
        i = j;
    else, i = i + 1; end
end
end

function shadedBand(ax, t, m, e, c)
fill(ax, [t fliplr(t)], [m+e fliplr(m-e)], c, 'FaceAlpha',0.15, ...
    'EdgeColor','none', 'HandleVisibility','off');
end

function s = ternaryStr(c,a,b), if c, s=a; else, s=b; end, end
