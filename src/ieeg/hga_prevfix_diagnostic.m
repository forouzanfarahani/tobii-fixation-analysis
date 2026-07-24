%% DIAGNOSTIC: is the pre-fixation HGA structure the PREVIOUS fixation?
%
%  THE OBSERVATION
%  In the face-vs-nonface plots, several MTL pairs (A2-A3, B2-B3, B3-B4,
%  B1-B2) show the on-face trace ELEVATED from about -0.30 to -0.05 s, then
%  dropping sharply at fixation onset. That structure sits inside the
%  baseline window [-0.3 -0.05], so the baseline is not neutral.
%
%  THE HYPOTHESIS
%  In free viewing, a fixation that lands on a face is often PRECEDED by
%  another fixation on the same face or person. The pre-t=0 elevation would
%  then be the previous fixation's own face response, still running when the
%  current epoch starts. The "baseline" therefore contains signal, and the
%  contrast subtracts a face response from a face response.
%
%  THE TEST
%  Split current fixations by what the PREVIOUS fixation was:
%     prevNonFace : previous fixation was NOT on a face
%     prevFace    : previous fixation WAS on a face
%  If the hypothesis holds, the pre-t=0 elevation should largely vanish in
%  the prevNonFace subset and be strongest in the prevFace subset.
%
%  HOW TO READ IT
%    prevNonFace flat before t=0, prevFace elevated  -> hypothesis SUPPORTED.
%        The baseline is contaminated by carry-over. Move to deconvolution,
%        or use only prevNonFace fixations.
%    Both subsets show the same pre-t=0 shape          -> hypothesis REJECTED.
%        Something else drives it. Candidates: the fixation-onset time is
%        systematically wrong, or the effect is genuinely anticipatory.
%
%  IMPORTANT: "previous fixation" is defined on the FULL fixation list,
%  before any ambiguity or in-movie filtering. Filtering first and then
%  taking row k-1 would give the previous SURVIVING fixation, which can be
%  several fixations earlier and would invalidate the test.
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
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_prevfix';

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
movieNum    = 2;
referencing = 'bipolar';          % bipolar: the saccade-spike control showed
                                  % CMR is artifact-dominated at t=0 for HGA
applyNotch  = true;

anatTargets    = {'HPC','AMY','PHG','ENT'};
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';
coordFile      = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

epochWin    = [-0.5 0.5];
baseWin     = [-0.3 -0.05];       % the window under suspicion; kept as-is so
                                  % the plots are comparable to the originals

hgaFreqs    = 70:10:150;
filterDur   = 0.15;
bandNorm    = 'logz';

ambiguousMode = 'face';           % match the main script
requireInMovie = true;

% ClusterFix onset correction (same as unfold_saccade_theta / saccade control)
fixationOnsetShiftEyeSamples = 3;
eyeTrackerFsHz               = 120;

% predecessor definition
maxPrevGapSec = 1.0;              % if the previous fixation is further back
                                  % than this, treat the predecessor as
                                  % UNKNOWN and drop the trial: a long gap
                                  % means a blink or tracking loss, so the
                                  % carry-over logic does not apply
minTrials     = 15;

%% Load EDF -----------------------------------------------------------------
taskDir = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
[startSec, endSec, mInfo] = loadMovieWindow(timesDir, subID, block, movieNum);
fprintf('%s block %d movie %d: [%.1f, %.1f] s (%.1f s)\n', ...
    subID, block, movieNum, startSec, endSec, mInfo.durationSec);

edfName = sprintf('%s_FilmFest_Block%d.EDF', subID, block);
edfPath = fullfile(taskDir, edfName);
if exist(edfPath,'file') ~= 2
    hits = dir(fullfile(taskDir, '**', edfName));
    if isempty(hits), hits = dir(fullfile(taskDir, '**', '*.EDF')); end
    assert(~isempty(hits), 'EDF not found: %s', edfName);
    edfPath = fullfile(hits(1).folder, hits(1).name);
end

D = ieeg_common(edfPath, startSec, endSec, 'PadSec', 1, 'ApplyNotch', applyNotch);
fs = D.fs;
[data, labels] = ieeg_reref(D.data, D.labels, referencing);

%% Contacts -----------------------------------------------------------------
[wantRaw, anatT] = selectContactsByAnatomy(coordFile, anatTargets, ...
    'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
    'Hemisphere', anatHemi, 'Verbose', false);
[keepIdx, channels, srcLab] = matchRerefLabels(labels, wantRaw, referencing);
assert(~isempty(channels), 'No channels matched.');
fprintf('%d channels under "%s": %s\n', numel(channels), referencing, strjoin(channels,' '));

%% Fixations, WITH predecessor labels ---------------------------------------
faceStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
facePath = fullfile(faceDir, [faceStem '_face.csv']);
assert(exist(facePath,'file')==2, 'face file not found: %s', facePath);
F = readtable(facePath);

% Sort by absolute time. Do NOT trust row order.
[~, ord] = sort(double(F.start_tobii_us));
F = F(ord, :);

onFaceRaw = logical(F.on_face);
amb       = logical(F.ambiguous);

% Apply ambiguity routing to the FULL list first, so predecessor labels use
% the same definition of "on face" that the analysis uses.
onFace = onFaceRaw;
switch lower(ambiguousMode)
    case 'exclude'   % handled below via keepF; predecessor still uses raw
        % leave onFace as-is
    case 'face',    onFace(amb) = true;
    case 'nonface', onFace(amb) = false;
    otherwise, error('ambiguousMode must be exclude, face, or nonface.');
end

% ---- PREDECESSOR on the FULL list (this is the point of the diagnostic) --
nF        = height(F);
tStartUs  = double(F.start_tobii_us);
prevOnFace = [false; onFace(1:end-1)];
prevGapSec = [Inf;  diff(tStartUs)/1e6];
hasPrev    = [false; true(nF-1,1)] & (prevGapSec <= maxPrevGapSec);
if strcmpi(ambiguousMode,'exclude')
    % a predecessor that was itself ambiguous has an undefined label
    prevAmb = [false; amb(1:end-1)];
    hasPrev = hasPrev & ~prevAmb;
end

% ---- now the usual trial filtering --------------------------------------
keepF = true(nF,1);
if strcmpi(ambiguousMode,'exclude'), keepF = keepF & ~amb; end
if requireInMovie && ismember('in_movie', F.Properties.VariableNames)
    keepF = keepF & logical(F.in_movie);
end
keepF = keepF & hasPrev;          % predecessor must be defined

%% Times --------------------------------------------------------------------
onsetTobiiUs = median(tStartUs - F.onset_s*1e6);
edfSec = tobiiToEDF(tStartUs, startSec, onsetTobiiUs, fs);
locIdx = round((edfSec - D.t(1)) * fs) + 1;

% ClusterFix early-detection correction, same as for saccades
shiftIeegSamps = round(fixationOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));
if shiftIeegSamps ~= 0
    locIdx = locIdx + shiftIeegSamps;
    fprintf('ClusterFix shift: %+d eye samp @%g Hz = %+.2f ms = %+d iEEG samp\n', ...
        fixationOnsetShiftEyeSamples, eyeTrackerFsHz, ...
        1000*fixationOnsetShiftEyeSamples/eyeTrackerFsHz, shiftIeegSamps);
end

win = round(epochWin(1)*fs) : round(epochWin(2)*fs);
tt  = win / fs;
baseMask = tt >= baseWin(1) & tt <= baseWin(2);

%% The four cells -----------------------------------------------------------
%  current x previous
cell_FF = keepF &  onFace &  prevOnFace;   % face  after face
cell_FN = keepF &  onFace & ~prevOnFace;   % face  after non-face   <-- key
cell_NF = keepF & ~onFace &  prevOnFace;   % non   after face
cell_NN = keepF & ~onFace & ~prevOnFace;   % non   after non-face   <-- key

fprintf('\n---- trial counts (current x previous) ----\n');
fprintf('              prev FACE   prev NONFACE\n');
fprintf('  cur FACE      %4d          %4d\n', sum(cell_FF), sum(cell_FN));
fprintf('  cur NONFACE   %4d          %4d\n', sum(cell_NF), sum(cell_NN));
fprintf('  (dropped for undefined predecessor: %d)\n', sum(~hasPrev));

% Does the predecessor predict the current label? If faces are clustered in
% time, this will be far from independent, which is itself the mechanism.
a = sum(cell_FF); b = sum(cell_FN); c = sum(cell_NF); d = sum(cell_NN);
pFace_givenPrevFace    = a / max(a+c, 1);
pFace_givenPrevNonFace = b / max(b+d, 1);
fprintf('\nP(current on-face | previous on-face)    = %.2f\n', pFace_givenPrevFace);
fprintf('P(current on-face | previous non-face)   = %.2f\n', pFace_givenPrevNonFace);
if pFace_givenPrevFace > pFace_givenPrevNonFace + 0.15
    fprintf(['-> Fixations on faces CLUSTER in time. That is the mechanism\n' ...
             '   that would put a previous face response inside the baseline.\n']);
else
    fprintf(['-> Face fixations do NOT strongly cluster. The carry-over\n' ...
             '   explanation is weaker, so if the pre-t=0 structure is still\n' ...
             '   there, look elsewhere.\n']);
end

enough = sum(cell_FN) >= minTrials && sum(cell_NN) >= minTrials;
if ~enough
    warning(['Fewer than %d trials in a prev-NONFACE cell (FN=%d, NN=%d). ' ...
             'The key comparison will be noisy; treat the result as indicative.'], ...
        minTrials, sum(cell_FN), sum(cell_NN));
end

if ~exist(outDir,'dir'), mkdir(outDir); end

%% Per-channel --------------------------------------------------------------
R = struct('channel',{},'anatStr',{},'tt',{}, ...
    'FF',{},'FN',{},'NF',{},'NN',{}, ...
    'preFF',{},'preFN',{},'preNF',{},'preNN',{});

for kc = 1:numel(channels)
    sig = data(keepIdx(kc), :);
    if all(~isfinite(sig)), continue; end

    ar = anatT(ismember(anatT.label, srcLab{kc}), :);
    if isempty(ar), anatStr = '';
    else
        anatStr = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    hga = computeHGA(sig, fs, 'freqs', hgaFreqs, ...
        'filterDur', filterDur, 'bandNorm', bandNorm);

    % One pooled baseline across ALL four cells, so the cells stay on a
    % common scale and any difference between them is real, not a
    % normalization artifact.
    allIdxKeep = locIdx(keepF);
    [epAll, ~, bi] = epochHGA(hga, allIdxKeep, allIdxKeep, win, baseMask, 'pooled');
    if size(epAll,1) < 4*minTrials, continue; end
    mu = bi.mu; sd = bi.sd;

    cutRaw = @(sel) rawEpochs(hga, locIdx(sel), win);
    z = @(x) (x - mu) / sd;

    eFF = z(cutRaw(cell_FF));  eFN = z(cutRaw(cell_FN));
    eNF = z(cutRaw(cell_NF));  eNN = z(cutRaw(cell_NN));

    pre = @(e) mean(mean(e(:, baseMask), 2));   % mean level in the baseline win

    R(end+1) = struct('channel',channels{kc},'anatStr',anatStr,'tt',tt, ...
        'FF',eFF,'FN',eFN,'NF',eNF,'NN',eNN, ...
        'preFF',pre(eFF),'preFN',pre(eFN),'preNF',pre(eNF),'preNN',pre(eNN)); %#ok<SAGROW>
end

assert(~isempty(R), 'No channel produced usable epochs.');

%% VERDICT ------------------------------------------------------------------
% The pre-t=0 face-minus-nonface difference, computed separately for
% trials whose predecessor was a face vs not a face.
fprintf('\n============ PRE-t=0 CONTRAST BY PREDECESSOR ============\n');
fprintf('%-10s  prevFACE(FF-NF)  prevNON(FN-NN)   shrinkage\n', 'channel');
shrink = nan(numel(R),1);
for i = 1:numel(R)
    dPrevFace = R(i).preFF - R(i).preNF;
    dPrevNon  = R(i).preFN - R(i).preNN;
    shrink(i) = abs(dPrevFace) - abs(dPrevNon);
    fprintf('%-10s     %+7.3f          %+7.3f       %+7.3f\n', ...
        R(i).channel, dPrevFace, dPrevNon, shrink(i));
end
fprintf('--------------------------------------------------------\n');
nShrunk = sum(shrink > 0);
fprintf('%d of %d channels show a SMALLER pre-t=0 contrast when the\n', nShrunk, numel(R));
fprintf('previous fixation was not a face.\n\n');
if nShrunk >= 0.7*numel(R)
    fprintf(['SUPPORTED. The pre-t=0 structure largely reflects the previous\n' ...
             'fixation. The baseline window contains carry-over signal, so\n' ...
             'the current contrast subtracts face response from face response.\n' ...
             'Next: deconvolution (y ~ 1 + condition + spl(isiPre,5)), or\n' ...
             'restrict to prev-nonface trials.\n']);
elseif nShrunk <= 0.3*numel(R)
    fprintf(['REJECTED. The pre-t=0 structure is NOT explained by the previous\n' ...
             'fixation. Look instead at: fixation onset timing, or a genuinely\n' ...
             'anticipatory effect.\n']);
else
    fprintf(['MIXED. No clean answer at this N. Worth repeating once more\n' ...
             'movies are labelled.\n']);
end
fprintf('========================================================\n\n');

%% Figure -------------------------------------------------------------------
nCh = numel(R);
nCol = 3; nRow = ceil(nCh/nCol);
figure('Color','w','Position',[40 40 460*nCol 300*nRow]);
tl = tiledlayout(nRow, nCol, 'TileSpacing','compact', 'Padding','compact');
for i = 1:nCh
    ax = nexttile(tl); hold(ax,'on');
    plotMeanSem(ax, R(i).tt, R(i).FN, [0.80 0.20 0.20], '-');   % face after non
    plotMeanSem(ax, R(i).tt, R(i).NN, [0.20 0.40 0.75], '-');   % non  after non
    plotMeanSem(ax, R(i).tt, R(i).FF, [0.80 0.20 0.20], ':');   % face after face
    plotMeanSem(ax, R(i).tt, R(i).NF, [0.20 0.40 0.75], ':');   % non  after face
    xline(ax,0,'k--'); yline(ax,0,'-','Color',[.8 .8 .8]);
    xregion_shade(ax, baseWin);
    grid(ax,'on'); title(ax, R(i).channel, 'Interpreter','none');
    if i == 1
        legend(ax, {'face | prev non','non | prev non', ...
                    'face | prev FACE','non | prev FACE'}, ...
            'Location','northwest','FontSize',7);
    end
end
xlabel(tl, 'time from fixation onset (s)');
ylabel(tl, 'HGA (z, common pooled baseline)');
title(tl, {sprintf('%s b%d m%d - does the PREVIOUS fixation explain the pre-t=0 structure?', ...
    subID, block, movieNum), ...
    'solid = previous fixation was NOT a face (should be flatter before t=0)'}, ...
    'Interpreter','none');

png = fullfile(outDir, sprintf('%s_b%d_m%d_prevfix_diagnostic.png', subID, block, movieNum));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
fprintf('Figure -> %s\n', png);

outMat = fullfile(outDir, sprintf('%s_b%d_m%d_prevfix_diagnostic.mat', subID, block, movieNum));
save(outMat, 'R','shrink','channels','referencing','epochWin','baseWin', ...
    'ambiguousMode','maxPrevGapSec');
fprintf('Saved -> %s\n', outMat);

%% ======================= local functions ================================
function ep = rawEpochs(hga, idx, win)
% Cut epochs WITHOUT normalizing. Normalization is applied afterwards using
% one common mu/sd so the four cells stay comparable.
n = numel(idx); L = numel(hga);
ep = nan(n, numel(win)); ok = false(n,1);
for it = 1:n
    s = idx(it) + win;
    if s(1) < 1 || s(end) > L, continue; end
    e = hga(s);
    if any(~isfinite(e)), continue; end
    ep(it,:) = e; ok(it) = true;
end
ep = ep(ok,:);
end

function plotMeanSem(ax, t, e, col, ls)
if isempty(e) || size(e,1) < 3, return; end
m = mean(e,1); s = std(e,0,1)/sqrt(size(e,1));
if strcmp(ls,'-')
    fill(ax, [t fliplr(t)], [m+s fliplr(m-s)], col, ...
        'FaceAlpha',0.12, 'EdgeColor','none', 'HandleVisibility','off');
end
plot(ax, t, m, 'Color', col, 'LineStyle', ls, 'LineWidth', 1.5);
end

function xregion_shade(ax, w)
yl = ylim(ax);
patch(ax, [w(1) w(2) w(2) w(1)], [yl(1) yl(1) yl(2) yl(2)], ...
    [0.6 0.6 0.6], 'FaceAlpha',0.08, 'EdgeColor','none', ...
    'HandleVisibility','off');
uistack(findobj(ax,'Type','patch'), 'bottom');
end
