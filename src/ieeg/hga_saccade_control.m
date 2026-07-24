%% POSITIVE CONTROL: HGA locked to SACCADE onset
%
%  PURPOSE. This is not a scientific result. It is a diagnostic that answers
%  one question: can this pipeline detect an HGA response that we already
%  know is there?
%
%  Every visually responsive contact should show an HGA increase after
%  saccade onset, because a saccade delivers new visual input to the fovea.
%  This is one of the most reliable effects in free-viewing iEEG. If the
%  pipeline cannot find it on occipital, fusiform, or lateral temporal
%  contacts, then a null in the amygdala face contrast tells you nothing
%  about the amygdala, and the problem is upstream.
%
%  HOW TO READ THE OUTPUT
%    Visual contacts show a clear post-saccadic HGA rise      -> pipeline OK,
%                                                                trust the null
%    Visual contacts show nothing                             -> pipeline broken,
%                                                                fix before
%                                                                interpreting
%                                                                anything
%
%  Contacts are split into a VISUAL set (expected to respond, the actual
%  control) and an MTL set (the contacts used in the face contrast, shown
%  for comparison, not expected to be as strong).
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
fixDir   = 'D:\Data\eyetracking_data\sac_fix';      % _fix.mat lives here
outDir   = 'D:\Data\eyetracking_data\ieeg_hga_saccade';

%% Settings -----------------------------------------------------------------
subID       = 'NY961';
block       = 2;
movieNum    = 2;
referencing = 'bipolar';           % match the face script so the comparison holds
applyNotch  = true;
closeFigures= false;              % keep figures open, you want to look at these

% --- the control set: contacts that SHOULD respond ------------------------
% Fusiform and lateral temporal are visually responsive and present on these
% shanks. If nothing shows up here, nothing is working.
visualTargets = {'FUS'};          % add explicit FreeSurfer names if you want
                                  % e.g. {'FUS','ctx-rh-middletemporal'}
mtlTargets    = {'HPC','AMY','PHG','ENT'};   % the face-contrast contacts
anatPctThr     = 50;
anatRequireTop = true;
anatHemi       = 'both';
coordFile      = fullfile('D:\Data\eyetracking_data\dk_d3_T1-based', subID, 'coordinates.csv');

% --- epoching -------------------------------------------------------------
% Wider than the face script. A post-saccadic visual response can run several
% hundred ms, and a wider baseline is more stable.
epochWin    = [-0.4 0.8];
baseWin     = [-0.4 -0.1];

% --- HGA ------------------------------------------------------------------
hgaFreqs    = 70:10:150;
filterDur   = 0.15;
bandNorm    = 'logz';

% --- saccade selection ----------------------------------------------------
% ISI gate: keep a saccade only if the neighbouring saccades are at least
% isiGate away on BOTH sides. This is the same logic as the theta pipeline.
% It stops the next saccade's response leaking into the window.
% Set to 0 to keep all saccades.
isiGate     = 0.250;              % s
minTrials   = 20;

% --- ClusterFix onset correction (same values as unfold_saccade_theta) ----
% ClusterFix runs its velocity threshold on a smoothed eye trace, so detected
% saccade onsets land a few samples EARLIER than true motion onset. On this
% recording the bias is ~3 samples at the EYE TRACKER rate (120 Hz), ~25 ms.
% That is NOT 3 samples at the iEEG rate (~1.5 ms at fs=2048), so it is
% configured in eye-tracker samples and converted.
saccadeOnsetShiftEyeSamples = 3;
eyeTrackerFsHz              = 120;

%% Movie window + EDF -------------------------------------------------------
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
[visRaw, visT] = selectContactsByAnatomy(coordFile, visualTargets, ...
    'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
    'Hemisphere', anatHemi, 'Verbose', false);
[mtlRaw, mtlT] = selectContactsByAnatomy(coordFile, mtlTargets, ...
    'PctThreshold', anatPctThr, 'RequireTop', anatRequireTop, ...
    'Hemisphere', anatHemi, 'Verbose', false);

[visIdx, visCh, visSrc] = matchRerefLabels(labels, visRaw, referencing);
[mtlIdx, mtlCh, mtlSrc] = matchRerefLabels(labels, mtlRaw, referencing);

fprintf('Control (visual) contacts: %s\n', strjoin(visCh, ' '));
fprintf('MTL contacts:              %s\n', strjoin(mtlCh, ' '));
assert(~isempty(visCh), ...
    ['No visual control contacts found. Widen visualTargets, or pass explicit ' ...
     'FreeSurfer names such as ctx-rh-middletemporal.']);

% analyze both sets together, tagged
allIdx = [visIdx(:); mtlIdx(:)];
allCh  = [visCh(:);  mtlCh(:)];
allSrc = [visSrc(:); mtlSrc(:)];
allSet = [repmat({'VISUAL'}, numel(visCh), 1); repmat({'MTL'}, numel(mtlCh), 1)];
anatAll = [visT; mtlT];

%% Saccade onsets -----------------------------------------------------------
% Convention taken verbatim from unfold_saccade_theta.m so the two analyses
% see the SAME events. _fix.mat holds an `events` table with a `type` column;
% saccades are the rows where type == "saccade".
fixStem = sprintf('%s_movie_block_%d_movie_%d', subID, block, movieNum);
fpath   = fullfile(fixDir, [fixStem '_fix.mat']);
assert(exist(fpath,'file')==2, 'no _fix.mat for movie %d: %s', movieNum, fpath);
Sfx = load(fpath);
[sacTable, tobiiOnsetUs] = getSaccades(Sfx);

edfSec  = tobiiToEDF(sacTable.start_tobii_us, startSec, tobiiOnsetUs, fs);
sacSamp = round((edfSec - D.t(1))*fs) + 1;

% ClusterFix early-detection correction. ClusterFix runs its velocity
% threshold on a smoothed eye trace, so detected onsets land a few samples
% EARLY. The bias is ~3 samples at the EYE TRACKER rate (120 Hz), roughly
% 25 ms, which is NOT 3 samples at the iEEG rate. Convert before clipping.
shiftMs        = 1000 * saccadeOnsetShiftEyeSamples / eyeTrackerFsHz;
shiftIeegSamps = round(saccadeOnsetShiftEyeSamples * (fs / eyeTrackerFsHz));
if shiftIeegSamps ~= 0
    sacSamp = sacSamp + shiftIeegSamps;
end
sacSamp = sacSamp(sacSamp>=1 & sacSamp<=size(D.data,2));
sacSamp = sort(sacSamp(:));
fprintf('movie %d: %d saccades (ClusterFix shift %+d eye samp @%g Hz = %+.2f ms = %+d iEEG samp @%g Hz)\n', ...
    movieNum, numel(sacSamp), saccadeOnsetShiftEyeSamples, eyeTrackerFsHz, ...
    shiftMs, shiftIeegSamps, fs);

sacSec = (sacSamp - 1)/fs + D.t(1);

% --- ISI gate -------------------------------------------------------------
% Symmetric: keep a saccade only if BOTH neighbours are at least isiGate
% away. Same rule as compare_reref_theta_pooled. This stops the next
% saccade's response leaking into the window. The Unfold pipeline uses no
% gate because deconvolution handles overlap; here there is no
% deconvolution, so the gate does that job.
if isiGate > 0
    d = diff(sacSec);
    okPrev = [false; d >= isiGate];
    okNext = [d >= isiGate; false];
    keepS  = okPrev & okNext;
    fprintf('ISI gate %.0f ms: %d of %d saccades kept.\n', ...
        isiGate*1000, sum(keepS), numel(keepS));
else
    keepS = true(numel(sacSamp),1);
end
sacIdx = sacSamp(keepS);
assert(numel(sacIdx) >= minTrials, ...
    'Only %d saccades after gating. Lower isiGate or pool movies.', numel(sacIdx));

%% Epoch window -------------------------------------------------------------
win = round(epochWin(1)*fs) : round(epochWin(2)*fs);
tt  = win / fs;
baseMask = tt >= baseWin(1) & tt <= baseWin(2);
assert(any(baseMask), 'baseWin does not overlap epochWin.');

if ~exist(outDir,'dir'), mkdir(outDir); end

%% Per-channel --------------------------------------------------------------
% Single condition here, so epochHGA is called with the saccade set as BOTH
% inputs and only the first output is used. The pooled baseline then reduces
% to a baseline over that one set, which is what we want.
res = struct('channel',{},'set',{},'anatStr',{},'tt',{},'mean',{},'sem',{}, ...
             'n',{},'peak',{},'peakT',{},'tPeak',{});

for kc = 1:numel(allCh)
    sig = data(allIdx(kc), :);
    if all(~isfinite(sig))
        warning('Channel "%s" all NaN/Inf - skipping', allCh{kc}); continue
    end

    ar = anatAll(ismember(anatAll.label, allSrc{kc}), :);
    if isempty(ar)
        anatStr = '';
    else
        anatStr = strjoin(arrayfun(@(i) sprintf('%s %s %.0f%%', ...
            ar.label{i}, ar.region{i}, ar.pct(i)), 1:height(ar), ...
            'UniformOutput', false), ' | ');
    end

    hga = computeHGA(sig, fs, 'freqs', hgaFreqs, ...
        'filterDur', filterDur, 'bandNorm', bandNorm);

    ep = epochHGA(hga, sacIdx, sacIdx, win, baseMask, 'pooled');
    if size(ep,1) < minTrials
        warning('Channel "%s": only %d clean epochs - skipping', allCh{kc}, size(ep,1));
        continue
    end

    m = mean(ep,1); s = std(ep,0,1)/sqrt(size(ep,1));

    % one-sample t against the baseline-normalized zero, per timepoint
    tvals = m ./ s;

    post = tt > 0 & tt < 0.5;
    [pk, pi] = max(m(post)); pt = tt(post); pt = pt(pi);
    tpk = max(tvals(post));

    res(end+1) = struct('channel',allCh{kc},'set',allSet{kc},'anatStr',anatStr, ...
        'tt',tt,'mean',m,'sem',s,'n',size(ep,1), ...
        'peak',pk,'peakT',pt,'tPeak',tpk); %#ok<SAGROW>

    fprintf('%-6s %-10s n=%3d  peak %+.2f z at %+.0f ms  (max t = %.1f)\n', ...
        allSet{kc}, allCh{kc}, size(ep,1), pk, pt*1000, tpk);
end

assert(~isempty(res), 'No channel produced a usable epoch set.');

%% VERDICT ------------------------------------------------------------------
isVis = strcmp({res.set}, 'VISUAL');
fprintf('\n===================== CONTROL VERDICT =====================\n');
if any(isVis)
    vpk = [res(isVis).tPeak];
    fprintf('Visual contacts: max t across contacts = %.1f\n', max(vpk));
    if max(vpk) > 4
        fprintf(['PASS. Visual contacts show a clear post-saccadic HGA rise.\n' ...
                 'The pipeline can detect an HGA response, so a null in the\n' ...
                 'face contrast is about the design or the effect, not the code.\n']);
    elseif max(vpk) > 2
        fprintf(['WEAK. Something is there but it is small. Check the trial\n' ...
                 'count, the referencing, and whether saccade times are\n' ...
                 'correctly aligned to EDF time.\n']);
    else
        fprintf(['FAIL. Visual contacts show no post-saccadic HGA. Do not\n' ...
                 'interpret the face null until this is fixed. Most likely\n' ...
                 'causes, in order: saccade-to-EDF time alignment, wrong\n' ...
                 'movie window, or HGA extraction.\n']);
    end
end

% Second reference point: the contacts where the theta work already found a
% robust saccade-locked response. If HGA is flat on D2/D3/B3 while theta ITPC
% is strong there, that is informative rather than alarming (phase reset and
% broadband power are different measures), but it is worth seeing.
knownTheta = {'D2','D3','B3'};
kt = find(ismember(strrep({res.channel},'_lap',''), knownTheta));
if ~isempty(kt)
    fprintf('\nKnown saccade-theta contacts (from the theta pipeline):\n');
    for i = kt
        fprintf('  %-8s peak %+.2f z at %+.0f ms (t = %.1f)\n', ...
            res(i).channel, res(i).peak, res(i).peakT*1000, res(i).tPeak);
    end
end
fprintf('===========================================================\n\n');

%% Figure -------------------------------------------------------------------
figure('Color','w','Position',[80 80 1150 780]);
tl = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

for si = 1:2
    if si == 1, sel = find(isVis);  ttl = 'VISUAL control contacts';
    else,       sel = find(~isVis); ttl = 'MTL contacts (face-contrast set)'; end
    if isempty(sel), continue; end

    ax = nexttile(tl); hold(ax,'on');
    cols = lines(numel(sel));
    h = gobjects(numel(sel),1);
    for i = 1:numel(sel)
        r = res(sel(i));
        fill([r.tt fliplr(r.tt)], [r.mean+r.sem fliplr(r.mean-r.sem)], ...
            cols(i,:), 'FaceAlpha',0.12, 'EdgeColor','none', ...
            'HandleVisibility','off', 'Parent',ax);
        h(i) = plot(ax, r.tt, r.mean, 'Color', cols(i,:), 'LineWidth', 1.6);
    end
    xline(ax, 0, 'k--'); yline(ax, 0, '-', 'Color', [.7 .7 .7]);
    grid(ax,'on');
    legend(ax, h, {res(sel).channel}, 'Location','eastoutside', 'Interpreter','none');
    ylabel(ax, 'HGA (z vs baseline)');
    title(ax, ttl);
end
xlabel(tl.Children(1), 'time from saccade onset (s)');
title(tl, sprintf('%s b%d m%d - saccade-locked HGA (%s, ISI gate %.0f ms, n=%d)', ...
    subID, block, movieNum, referencing, isiGate*1000, numel(sacIdx)), ...
    'Interpreter','none');

png = fullfile(outDir, sprintf('%s_b%d_m%d_hga_saccade_control.png', subID, block, movieNum));
try, exportgraphics(gcf, png, 'Resolution',150); catch, print(gcf, png, '-dpng'); end
fprintf('Figure -> %s\n', png);

%% Save ---------------------------------------------------------------------
outMat = fullfile(outDir, sprintf('%s_b%d_m%d_hga_saccade_control.mat', subID, block, movieNum));
save(outMat, 'res','visCh','mtlCh','anatAll','referencing','isiGate', ...
    'epochWin','baseWin','hgaFreqs','filterDur','bandNorm');
fprintf('Saved -> %s\n', outMat);

%% ======================= local functions ================================
% getSaccades is COPIED VERBATIM from unfold_saccade_theta.m. Keep the two
% identical: if the _fix.mat layout ever changes, both must change together
% or the control stops testing the same events the theta pipeline uses.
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
