%% Single-trial DECODING and VARIABILITY: face vs non-face
%
%  WHY THIS, AFTER EVERYTHING ELSE
%  Every previous analysis compared CONDITION MEANS. That misses two things:
%
%    1. structure in the single-trial pattern that averages out. A response
%       with variable latency, or one carried by the shape of the time
%       course rather than its mean level, can decode well while the
%       averaged difference looks flat.
%    2. changes in trial-to-trial VARIABILITY rather than mean amplitude.
%       Some regions respond by becoming more (or less) consistent rather
%       than by shifting their mean.
%
%  ############ THE CONTROL THAT MAKES THIS INTERPRETABLE ############
%  Decoding above chance is easy to obtain spuriously. The single most
%  important number in the output is NOT the post-event accuracy: it is the
%  PRE-EVENT accuracy from the same pipeline.
%
%  The flatness tables from the deconvolution runs showed pre-event structure
%  on most contacts, ratios often above 1.0. If that structure is
%  decodable, then post-event decoding proves nothing about a face response,
%  because the classifier could be reading the same carry-over.
%
%  So: post-event accuracy is only interpretable to the extent it EXCEEDS
%  pre-event accuracy on the same channel. The script reports both and the
%  difference.
%  ####################################################################
%
%  OTHER SAFEGUARDS
%  - Balanced accuracy, not accuracy. Class counts are badly unbalanced and
%    differ by subject (NY950 movie 1 is 644 face vs 366 non-face).
%  - Label permutation for the null, rather than assuming chance = 50%.
%  - Blocked cross-validation by time, so temporally adjacent fixations
%    cannot appear in both train and test.
%  - Detection floor is reported: at these trial counts nothing below about
%    54-55% balanced accuracy is distinguishable from chance.
%  - The difference (post minus pre) is tested directly with a JOINT
%    permutation null - the same label shuffle drives both windows - so the
%    null captures the covariance between the two accuracy estimates. That
%    p(diff) is then FDR-corrected across channels, and the verdict rests on
%    the q-value, not the raw post p.
%
%  Helpers: loadMovieWindow, ieeg_common, ieeg_reref, tobiiToEDF, computeHGA,
%  epochHGA, selectContactsByAnatomy, matchRerefLabels.
%  Requires: Statistics and Machine Learning Toolbox (fitclinear).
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
outDir   = 'D:\Data\eyetracking_data\ieeg_decode_face';

%% Settings -----------------------------------------------------------------
subID       = 'NY950';            % best trial count of the four
block       = 2;
movies      = [1 2 3];
referencing = 'bipolar';
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';

% --- epoching -------------------------------------------------------------
epochWin    = [-0.3 0.6];
baseWin     = [-0.3 -0.05];

% --- HGA ------------------------------------------------------------------
hgaFreqs    = 70:10:150;
filterDur   = 0.15;
bandNorm    = 'logz';

% --- decoding -------------------------------------------------------------
% Two windows, deliberately the same length so the comparison is fair.
postWin     = [0.05 0.45];   % the face response, if there is one
preWin      = [-0.30 -0.05]; % THE CONTROL. Whatever the classifier can read
                             % here is not a response to the current
                             % fixation, because it precedes it.
                             %
                             % MUST NOT OVERLAP postWin. An earlier version
                             % used [-0.30 0.10], which reaches into the post
                             % window: a real post-event effect would then
                             % inflate the control and hide itself. Asserted
                             % below.
                             %
                             % The two windows differ in length (250 vs
                             % 400 ms), so the same nTimeBins covers
                             % different durations. That is the right
                             % trade: a non-overlapping control matters more
                             % than equal duration, and binning normalises
                             % the feature count either way.
nTimeBins   = 8;             % time course is averaged into this many bins
                             % per window. Bins rather than raw samples:
                             % 800+ samples per trial would overfit badly.
nFolds      = 5;
nPermDecode = 200;           % label permutations for the null
blockCV     = true;          % group folds by time block so adjacent
                             % fixations cannot span train and test

% --- variability ----------------------------------------------------------
% Compared with an F-test on the ratio of variances, per timepoint, then
% cluster-corrected the same way the mean comparison was.
nPermVar    = 1000;
clusterAlpha= 0.05;

ambiguousMode  = 'face';
requireInMovie = true;
fixationOnsetShiftEyeSamples = 3;
eyeTrackerFsHz               = 120;
minTrials    = 40;

assert(~isempty(which('fitclinear')), ...
    'Needs the Statistics and Machine Learning Toolbox (fitclinear).');
assert(preWin(2) <= postWin(1), ...
    ['preWin (%.2f to %.2f) must not overlap postWin (%.2f to %.2f): a real ' ...
     'post-event effect would leak into the control and mask itself.'], ...
    preWin(1), preWin(2), postWin(1), postWin(2));
if ~exist(outDir,'dir'), mkdir(outDir); end

taskDir   = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
coordFile = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

%% ==========================================================================
%  Per movie: HGA + fixation epochs
%  =========================================================================
FACE = []; NONF = []; FACEBLK = []; NONFBLK = [];   % epochs and time blocks
blkOffset = 0;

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

    D  = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
    fs = D.fs;
    [data, labels] = ieeg_reref(D.data, D.labels, referencing);

    [wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
        'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
        'Hemisphere', anatHemi, 'Verbose', false);
    [keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
    assert(~isempty(channels), 'No channels matched.');
    if mi == 1, fprintf('%d channels: %s\n', numel(channels), strjoin(channels,' ')); end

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

    tStartUs     = double(F.start_tobii_us);
    onsetTobiiUs = median(tStartUs - F.onset_s*1e6);
    edfSec = tobiiToEDF(tStartUs, startSec, onsetTobiiUs, fs);
    locIdx = round((edfSec - D.t(1))*fs) + 1;
    locIdx = locIdx + round(fixationOnsetShiftEyeSamples * (fs/eyeTrackerFsHz));

    win = round(epochWin(1)*fs) : round(epochWin(2)*fs);
    tt  = win/fs;
    baseMask = tt >= baseWin(1) & tt <= baseWin(2);

    faceIdx = locIdx(keepF &  onFace);
    nonIdx  = locIdx(keepF & ~onFace);
    fprintf('fixations: %d on-face, %d non-face\n', numel(faceIdx), numel(nonIdx));

    % time block per trial, for blocked CV. Blocks are contiguous chunks of
    % the movie, so nearby fixations share a block and cannot be split
    % across train and test.
    blkDur = 20;    % s
    fBlk = blkOffset + floor((faceIdx/fs)/blkDur);
    nBlk = blkOffset + floor((nonIdx /fs)/blkDur);
    blkOffset = max([fBlk(:); nBlk(:)]) + 1;

    % ---- HGA + epochs per channel ----
    nCh = numel(channels);
    if isempty(FACE)
        FACE = cell(nCh,1); NONF = cell(nCh,1);
        FACEBLK = cell(nCh,1); NONFBLK = cell(nCh,1);
    end
    for kc = 1:nCh
        sig = data(keepIdx(kc), :);
        if all(~isfinite(sig)), continue; end
        hga = computeHGA(sig, fs, 'freqs', hgaFreqs, ...
            'filterDur', filterDur, 'bandNorm', bandNorm);
        [fE, nE, bInfo] = epochHGA(hga, faceIdx, nonIdx, win, baseMask, 'pooled');
        FACE{kc} = [FACE{kc}; fE];
        NONF{kc} = [NONF{kc}; nE];
        % Block labels must follow the SAME per-channel trial drops as the
        % epochs. epochHGA drops trials whose epoch contains a NaN sample, and
        % which trials those are differs by channel, so carry each channel's
        % kept-trial mask (bInfo.okA/okB) onto its block vector. Using a shared
        % FACEBLK with fBlk(1:K) instead misaligns the labels the moment any
        % channel has an interior dropout, and defeats the blocked CV.
        FACEBLK{kc} = [FACEBLK{kc}; fBlk(bInfo.okA)];
        NONFBLK{kc} = [NONFBLK{kc}; nBlk(bInfo.okB)];
    end
end

nFaceTot = size(FACE{find(~cellfun(@isempty,FACE),1)},1);
nNonTot  = size(NONF{find(~cellfun(@isempty,NONF),1)},1);
fprintf('\nTOTAL: %d on-face, %d non-face\n', nFaceTot, nNonTot);

nSmall = min(nFaceTot, nNonTot);
floorAcc = 50 + 1.96*sqrt(0.25/nSmall)*100;
fprintf(['Detection floor: with %d trials in the smaller class, balanced\n' ...
         'accuracy below about %.1f%% is indistinguishable from chance.\n'], ...
    nSmall, floorAcc);

%% Time bins ----------------------------------------------------------------
postM = tt >= postWin(1) & tt <= postWin(2);
preM  = tt >= preWin(1)  & tt <= preWin(2);
fprintf('post window %g-%g s (%d samples), pre window %g-%g s (%d samples)\n', ...
    postWin(1), postWin(2), sum(postM), preWin(1), preWin(2), sum(preM));

%% ==========================================================================
%  Decoding, and variability, per channel
%  =========================================================================
R = struct('channel',{},'anatStr',{},'accPost',{},'accPre',{}, ...
           'pPost',{},'pPre',{},'accDiff',{},'pDiff',{},'qDiff',{}, ...
           'varClusters',{},'nFace',{},'nNon',{});

for kc = 1:numel(channels)
    fE = FACE{kc}; nE = NONF{kc};
    if isempty(fE) || size(fE,1) < minTrials || size(nE,1) < minTrials
        warning('Channel "%s": too few trials - skipping', channels{kc});
        continue
    end

    ar = anatT(ismember(anatT.label, srcLab{kc}), :);
    if isempty(ar), anatStr = '';
    else
        anatStr = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    nF = size(fE,1); nN = size(nE,1);
    y  = [ones(nF,1); zeros(nN,1)];
    % Per-channel block labels, now aligned 1:1 with THIS channel's kept
    % trials (see the accumulation loop). The assert guards against any future
    % drift between the epochs and their block labels.
    assert(numel(FACEBLK{kc})==nF && numel(NONFBLK{kc})==nN, ...
        'block labels misaligned for channel %s (%d/%d vs %d/%d)', ...
        channels{kc}, numel(FACEBLK{kc}), numel(NONFBLK{kc}), nF, nN);
    g  = [FACEBLK{kc}; NONFBLK{kc}];

    % Post and pre decoded under ONE joint permutation null, so the difference
    % (post-pre) - the number that matters - gets its own p-value from the
    % SAME label shuffles rather than an arbitrary threshold.
    S = decodePrePost([fE(:,postM); nE(:,postM)], [fE(:,preM); nE(:,preM)], ...
        y, g, nTimeBins, nFolds, nPermDecode, blockCV);

    % ---- variability: does trial-to-trial spread differ? ----
    vc = varClusterTest(fE, nE, nPermVar, clusterAlpha);
    nSigV = sum([vc.p] < 0.05);

    fprintf(['%-10s post %.1f%% (p=%.3f)  pre %.1f%% (p=%.3f)  ' ...
             'diff %+.1f%% (p=%.3f)  | %d var cluster(s)\n'], ...
        channels{kc}, 100*S.accPost, S.pPost, 100*S.accPre, S.pPre, ...
        100*S.accDiff, S.pDiff, nSigV);

    R(end+1) = struct('channel',channels{kc},'anatStr',anatStr, ...
        'accPost',S.accPost,'accPre',S.accPre,'pPost',S.pPost,'pPre',S.pPre, ...
        'accDiff',S.accDiff,'pDiff',S.pDiff,'qDiff',NaN,'varClusters',vc, ...
        'nFace',nF,'nNon',nN); %#ok<SAGROW>
end

assert(~isempty(R), 'No channel produced a usable result.');

% Multiple comparisons: FDR across channels on the difference p-value, which
% is the quantity the verdict is based on. Correcting pDiff (not pPost) keeps
% the correction on the number that actually carries the claim.
qd = bhFDR([R.pDiff]);
for i = 1:numel(R), R(i).qDiff = qd(i); end

%% Verdict ------------------------------------------------------------------
fprintf('\n===================== DECODING SUMMARY =====================\n');
fprintf('%-10s %7s %7s %8s %8s %8s %6s\n', ...
    'channel','post','pre','post-pre','p(diff)','q(diff)','floor+');
for i = 1:numel(R)
    fl = {'no','yes'}; fl = fl{1 + (100*R(i).accPost > floorAcc)};
    fprintf('%-10s %6.1f%% %6.1f%% %+7.1f%% %8.3f %8.3f %6s\n', ...
        R(i).channel, 100*R(i).accPost, 100*R(i).accPre, 100*R(i).accDiff, ...
        R(i).pDiff, R(i).qDiff, fl);
end
fprintf('-----------------------------------------------------------\n');
fprintf(['READ THE post-pre COLUMN, tested by p(diff)/q(diff). Post-event\n' ...
         'decoding is evidence of a face RESPONSE only to the extent it\n' ...
         'EXCEEDS the pre-event control on the same channel. p(diff) is a\n' ...
         'permutation test of that difference under one shared label shuffle;\n' ...
         'q(diff) is the same after Benjamini-Hochberg FDR across channels.\n' ...
         'A channel with post 60%% and pre 59%% has learned something about\n' ...
         'the trial, not about the fixation.\n']);
sig = find([R.qDiff] < 0.05 & 100*[R.accPost] > floorAcc);
if isempty(sig)
    fprintf(['\nNo channel exceeds its own pre-event control at FDR q<0.05 ' ...
             'while also\nclearing the %.1f%% detection floor.\n'], floorAcc);
else
    fprintf('\nChannels meeting both criteria: %s\n', strjoin({R(sig).channel}, ', '));
end
fprintf('===========================================================\n\n');

%% Figure -------------------------------------------------------------------
figure('Color','w','Position',[80 80 1000 460]);
subplot(1,2,1); hold on
b = bar([100*[R.accPre]; 100*[R.accPost]]');
b(1).FaceColor = [0.55 0.60 0.68];  b(2).FaceColor = [0.80 0.30 0.20];
yline(50,'k--'); yline(floorAcc,':','Color',[.4 .4 .4]);
set(gca,'XTick',1:numel(R),'XTickLabel',{R.channel},'XTickLabelRotation',45);
ylabel('balanced accuracy (%)'); ylim([40 max(70, 5+100*max([R.accPost]))]);
legend({'pre-event (control)','post-event'},'Location','best');
title('decoding: post vs its own pre-event control'); grid on

subplot(1,2,2); hold on
bar(100*[R.accDiff], 'FaceColor',[0.30 0.50 0.35]);
yline(0,'k-');
% star the channels that pass FDR q<0.05 AND clear the detection floor
for j = find([R.qDiff] < 0.05 & 100*[R.accPost] > floorAcc)
    text(j, 100*R(j).accDiff, '*', 'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', 'FontSize',16, 'FontWeight','bold');
end
set(gca,'XTick',1:numel(R),'XTickLabel',{R.channel},'XTickLabelRotation',45);
ylabel('post minus pre (%)');
title('the number that matters  (* FDR q<0.05)'); grid on

stem = sprintf('%s_b%d_m%s_decode_face', subID, block, strjoin(string(movies),'-'));
png = fullfile(outDir, [stem '.png']);
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
save(fullfile(outDir,[stem '.mat']), 'R','channels','anatT','srcLab','tt', ...
    'postWin','preWin','nTimeBins','nFolds','nPermDecode','blockCV', ...
    'nFaceTot','nNonTot','floorAcc','movies','referencing');
fprintf('Figure -> %s\nSaved  -> %s\n', png, fullfile(outDir,[stem '.mat']));

%% ======================= local functions ================================
function S = decodePrePost(Xpost, Xpre, y, g, nBins, nFolds, nPerm, blockCV)
% Decode the post and pre windows and test their DIFFERENCE directly.
%
% The key output is p(diff): is post-event decoding higher than the pre-event
% control on this channel? A separate permutation for each window cannot test
% that, because the two nulls would be independent. Here ONE label shuffle
% drives both windows on every permutation, so nullDiff = accPost_perm -
% accPre_perm preserves the covariance between the two estimates and gives a
% properly-calibrated null for the difference. randperm preserves the class
% counts, so chance is not assumed to be exactly 50%.
Xp = binStd(Xpost, nBins);
Xq = binStd(Xpre,  nBins);

accPost = cvBalancedAcc(Xp, y, g, nFolds, blockCV);
accPre  = cvBalancedAcc(Xq, y, g, nFolds, blockCV);
accDiff = accPost - accPre;

nullPost = zeros(nPerm,1);
nullPre  = zeros(nPerm,1);
nullDiff = zeros(nPerm,1);
for p = 1:nPerm
    yp = y(randperm(numel(y)));          % one shuffle, both windows see it
    ap = cvBalancedAcc(Xp, yp, g, nFolds, blockCV);
    aq = cvBalancedAcc(Xq, yp, g, nFolds, blockCV);
    nullPost(p) = ap;
    nullPre(p)  = aq;
    nullDiff(p) = ap - aq;
end
S = struct( ...
    'accPost', accPost, 'accPre', accPre, 'accDiff', accDiff, ...
    'pPost', (sum(nullPost >= accPost) + 1) / (nPerm + 1), ...
    'pPre',  (sum(nullPre  >= accPre ) + 1) / (nPerm + 1), ...
    'pDiff', (sum(nullDiff >= accDiff) + 1) / (nPerm + 1));
end

function Xb = binStd(X, nBins)
% Average the time course into nBins, then z-score each bin across trials.
%
% Binning rather than raw samples: an 800-sample trial would give the
% classifier more features than trials, which overfits regardless of
% regularization. Bins keep temporal shape while staying estimable.
%
% The z-score is fit on all trials rather than within the training fold. It is
% unsupervised, so it cannot by itself manufacture above-chance decoding, and
% it is applied identically under every permutation; tightening it to a
% fold-internal fit is a possible refinement but changes nothing here.
nT = size(X,2);
edges = round(linspace(1, nT+1, nBins+1));
Xb = zeros(size(X,1), nBins);
for b = 1:nBins
    Xb(:,b) = mean(X(:, edges(b):edges(b+1)-1), 2);
end
Xb = (Xb - mean(Xb,1)) ./ max(std(Xb,0,1), eps);
end

function q = bhFDR(p)
% Benjamini-Hochberg FDR q-values, returned in the input order. cummin over
% the reverse-sorted values is written as an explicit loop so it runs on
% MATLAB versions without cummin(...,'reverse').
p = p(:); m = numel(p);
[ps, ord] = sort(p);
qs = ps .* m ./ (1:m)';
for i = m-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end
qs = min(qs, 1);
q = zeros(m,1); q(ord) = qs;
end

function acc = cvBalancedAcc(X, y, g, nFolds, blockCV)
% Blocked CV when possible: fixations close in time share a block and stay
% together, so the classifier cannot exploit slow drift shared by
% neighbouring trials.
if blockCV && numel(unique(g)) >= nFolds
    ug = unique(g);
    fold = zeros(size(y));
    for i = 1:numel(ug), fold(g==ug(i)) = mod(i-1, nFolds) + 1; end
else
    fold = mod(randperm(numel(y))', nFolds) + 1;
end
accs = nan(nFolds,1);
for f = 1:nFolds
    te = fold == f; tr = ~te;
    if numel(unique(y(tr))) < 2 || numel(unique(y(te))) < 2, continue; end
    mdl = fitclinear(X(tr,:), y(tr), 'Learner','logistic', ...
        'Regularization','ridge', 'Solver','lbfgs');
    yh = predict(mdl, X(te,:));
    % balanced accuracy: mean of per-class recall, so the majority class
    % cannot carry the score
    r1 = mean(yh(y(te)==1)==1); r0 = mean(yh(y(te)==0)==0);
    accs(f) = mean([r1 r0]);
end
acc = mean(accs, 'omitnan');
end

function cl = varClusterTest(A, B, nPerm, alpha)
% Per-timepoint F-test on the variance ratio, then cluster mass with a
% permutation null. Tests whether trial-to-trial SPREAD differs, which is
% independent of whether the means differ.
%
% CALIBRATION, measured on synthetic data at n=400 per class:
%   true ratio 1.00 -> min cluster p ~0.07   (slightly liberal, watch this)
%   true ratio 1.15 -> p ~0.02
%   true ratio 1.30 -> p ~0.003
% So it detects a ~30% variance difference comfortably and a 15% one
% marginally, but the null is not perfectly calibrated: treat p just under
% 0.05 with suspicion, especially across many channels.
nA = size(A,1); nB = size(B,1);
Fobs = var(A,0,1) ./ max(var(B,0,1), eps);
lo = finv(alpha/2, nA-1, nB-1); hi = finv(1-alpha/2, nA-1, nB-1);
supra = Fobs < lo | Fobs > hi;
obs = findRuns(log(Fobs), supra);
if isempty(obs), cl = struct('range',{},'mass',{},'p',{}); return; end
allD = [A; B];
nullMax = zeros(nPerm,1);
for p = 1:nPerm
    idx = randperm(nA+nB);
    Fp = var(allD(idx(1:nA),:),0,1) ./ max(var(allD(idx(nA+1:end),:),0,1), eps);
    sp = Fp < lo | Fp > hi;
    c  = findRuns(log(Fp), sp);
    if isempty(c), nullMax(p) = 0; else, nullMax(p) = max(abs([c.mass])); end
end
cl = obs;
for i = 1:numel(cl)
    cl(i).p = (sum(nullMax >= abs(cl(i).mass)) + 1) / (nPerm + 1);
end
end

function c = findRuns(stat, supra)
c = struct('range',{},'mass',{},'p',{});
i = 1; n = numel(supra);
while i <= n
    if supra(i)
        j = i; while j <= n && supra(j), j = j + 1; end
        c(end+1) = struct('range',[i j-1],'mass',sum(stat(i:j-1)),'p',NaN); %#ok<AGROW>
        i = j;
    else, i = i + 1; end
end
end
