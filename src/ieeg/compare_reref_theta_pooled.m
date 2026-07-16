%% Compare saccade-artifact handling, POOLED across movies within a block
%
%  Saccade-locked theta power + ITPC across three references: CMR / WMREF /
%  bipolar, plus the panel-I local-vs-common-mode bootstrap and the
%  broadband+theta waveform, POOLED over all movies in a block to raise the
%  trial count.
%
%  NOTE: this is the ICA-FREE build. The ICA and OPTICAT (ICAHP) methods were
%  retired because the spike and the theta are entangled sources in this
%  recording -- any spike-shaped component also pulls out theta. Removing the
%  ICA fit (the slow step) makes this version run much faster. Artifact control
%  is now done with BIP (is the signal local?) rather than component removal.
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
shanks      = {'A','B','D','E','AT'};   % analyze+show these. Note: expandShanks
                                   % erases primes when matching, so 'A' also
                                   % pulls A', 'B' pulls B', 'E' pulls E'. This
                                   % set therefore covers A/A'/B/B'/D/E/E'/AT --
                                   % every shank in bootstrapContactSet and every
                                   % WM anchor in wmRef below.
% Per-shank white-matter contacts for the WMREF condition. Each row maps a
% shank prefix to one clean 100%-WM contact on that shank (from the NY961
% coordinates.xlsx parse). A shank not in the map falls back to unreferenced
% (guarded), which is why AT/D/E previously showed a bogus WMREF line.
% Primed shanks use double-quoted keys so the '' doesn't terminate the string.
% NOTE: A'9 is NOT clean (63% WM + 37% MT cortex) -- use A'7 instead.
wmRef = { ...
    'A',   'A9';   ...   % 100% WM
    "A'",  "A'7";  ...   % A'9 is contaminated; A'7 is clean WM
    'B',   'B8';   ...   % 100% WM
    "B'",  "B'8";  ...   % 100% WM (B'7 also clean)
    'D',   'D8';   ...   % 100% WM
    'E',   'E7';   ...   % 100% WM
    "E'",  "E'7";  ...   % 100% WM
    'AT',  'AT8';  ...   % 100% WM
    };
applyNotch  = true;

% theta / wavelet
thetaBand   = [4 8];
freqRange   = [2 30];
nFreq       = 40;
nCycles     = 7;
epochWin    = [-0.5 0.5];
baselineWin = [-0.4 -0.1];
% Symmetric ISI gate: drop saccades whose PRECEDING or FOLLOWING neighbour
% is closer than isiGate seconds. The old one-sided cull only cleaned the
% pre-saccade baseline; a saccade at +150 ms leaks into the post-saccade
% window where the theta lives, so gate both sides.
isiGate     = 0.2;                 % s; both sides

% diagnostics
showWaveform      = true;
plotLocalVsCommon = true;
localWin          = [0.05 0.45];
% Restrict the local-vs-common bootstrap to a named set of contacts. The
% bootstrap averages the BIP-minus-reference theta difference ACROSS contacts,
% so feeding it null contacts (WM, thalamus, entorhinal edge) dilutes the
% effect -- the 108-contact run gave BIP-CMR +0.10, p=0.27, versus +0.36 on the
% A-shank-only run. Set this to the contacts where the effect actually lives
% (hippocampus + parahippocampal) to test whether BIP preserves theta THERE.
% {} = use every loaded contact (old behaviour). Names must match chanList
% exactly (primed shanks use straight quotes, e.g. 'B''2').
bootstrapContactSet = {'B1','B2','B3','B4','B''1','B''2','B''3','D1','D2','D3','D4'};

% time-frequency (TFR) diagnostic: full-frequency saccade-locked power + ITPC
% maps for a few target channels, CMR vs bipolar side by side. This is the
% decisive "real oscillation vs onset transient" check:
%   - a real rhythm  = horizontal band sitting in the theta rows, extended in time
%   - a spike artifact = vertical broadband streak at t=0, narrow in time
% Memory-safe (running sums over trials, like the rest of the pipeline).
plotTFR      = true;
tfrChannels  = {'B3','B2','B''2','D3','D2','E''2'};
                                          % B3/B2 right hippocampus, B'2 left
                                          % hippocampus, D3/D2 right parahippocampal
                                          % (strongest ITPC in the dataset), E'2 left
                                          % entorhinal (96% ento) as an anatomical
                                          % control -- expected null. A4 was dropped:
                                          % it's an amygdala/ventricle border contact,
                                          % not hippocampus, so it never belonged here.
tfrFreqRange = [2 30];             % Hz, display range for the maps
tfrNumFreq   = 50;                 % frequency rows (log-spaced)
tfrNumCycles = 5;                  % wavelet cycles FOR THE MAIN MAP saved to .mat.
                                   % Lower than the 7-cycle theta analysis on purpose:
                                   % 5 cycles sharpens time resolution so you can
                                   % count cycles.
tfrCyclesList = [3 5 7];           % run the TFR at multiple cycle counts to test
                                   % wavelet smearing vs a genuine rhythm. Set to
                                   % [tfrNumCycles] to skip the sweep. Only the run
                                   % with cyc == tfrNumCycles is stored in the .mat's
                                   % Tfr struct; the others produce PNGs only.
                                   % Interpretation: if the horizontal theta band
                                   % narrows a lot in time as cycles drop, it was
                                   % wavelet smearing; if a multi-cycle band persists
                                   % at 3 cycles, it is a real oscillation.

%% Paths --------------------------------------------------------------------
if ismac
    baseDir = '/Volumes/research/liua05lab/liua05labspace/R01_Naturalistic_learning';
else
    baseDir = '\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\R01_Naturalistic_learning';
end
taskDir  = fullfile(baseDir, subID, 'tasks', sprintf('%s_FilmFest_Block%d-ECoG', subID, block));
timesDir = 'D:\Data\eyetracking_data\natus_triggers';
fixDir   = 'D:\Data\eyetracking_data\sac_fix';
outDir   = 'D:\Data\eyetracking_data\pooled_compare';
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
methodNames = {'CMR','WMREF','BIP'};

%% Per-movie processing, then pool -----------------------------------------
% Accumulators, filled after we know channel list + win from the first movie.
POOL = [];              % struct: POOL.(method){kc} = [pow epochs; ...] etc.
chanList = {};
fs = [];
nSacTotal = 0;
perMovieN = zeros(1,numel(moviesToPool));

%% PASS 1: load each movie, apply CMR/WMREF/BIP, epoch + pool ----------------
% Each movie is loaded and referenced separately, its saccade epochs normalized
% within-movie, and the running sums pooled across movies. With ICA gone this
% single pass produces every method, so there is no second pass.
nMovies = 0;            % count of movies successfully pooled
MV = {};                % per-movie TFR payloads (tfrCMR/tfrBIP/sacSamp) for the
                        % TFR section below. Holds only the TFR rows, NOT the
                        % full continuous data (that was an ICA-only need).
for mi = 1:numel(moviesToPool)
    mv = moviesToPool(mi);
    try
        L = loadMovieData(subID, block, mv, taskDir, timesDir, fixDir, ...
            shanks, wmRef, applyNotch, thetaBand, freqs, thetaMask, nCycles, ...
            epochWin, baselineWin, isiGate, tfrChannels);
    catch ME
        warning('Movie %d failed (%s) -- skipping.', mv, ME.message);
        continue;
    end
    if isempty(L), continue; end

    if isempty(chanList)
        chanList = L.chanList; fs = L.fs; win = L.win; tt = L.tt;
        nTh = sum(thetaMask);
        % Memory-safe accumulators: running SUMS over trials (not per-trial stores).
        % ITPC needs only sum of unit phasors (nTime x nThetaFreq); power/waveform
        % need only sum over trials (nTime). Memory is constant in trial count.
        for m = 1:numel(methodNames)
            nm = methodNames{m};
            POOL.(nm).powSum   = repmat({zeros(1,numel(win))}, 1, numel(chanList));
            POOL.(nm).phasorSum= repmat({zeros(numel(win),nTh)}, 1, numel(chanList));
            POOL.(nm).n        = zeros(1, numel(chanList));
        end
        POOL.bbSum = repmat({zeros(1,numel(win))}, 1, numel(chanList));
        POOL.thSum = repmat({zeros(1,numel(win))}, 1, numel(chanList));
        POOL.wvN   = zeros(1, numel(chanList));
    end
    % pool all methods now (add running sums; memory constant in N)
    for kc = 1:numel(chanList)
        for m = 1:numel(methodNames)
            nm = methodNames{m};
            POOL.(nm).powSum{kc}    = POOL.(nm).powSum{kc}    + L.(nm).powSum{kc};
            POOL.(nm).phasorSum{kc} = POOL.(nm).phasorSum{kc} + L.(nm).phasorSum{kc};
            POOL.(nm).n(kc)         = POOL.(nm).n(kc)         + L.(nm).n(kc);
        end
        POOL.bbSum{kc} = POOL.bbSum{kc} + L.bbSum{kc};
        POOL.thSum{kc} = POOL.thSum{kc} + L.thSum{kc};
        POOL.wvN(kc)   = POOL.wvN(kc)   + L.wvN(kc);
    end
    perMovieN(mi) = L.nSac; nSacTotal = nSacTotal + L.nSac;
    nMovies = nMovies + 1;
    % keep only the TFR rows + saccade samples for the per-channel TFR section
    if isfield(L,'tfrCMR')
        mvKeep = struct('tfrCMR',{L.tfrCMR}, 'tfrBIP',{L.tfrBIP}, 'sacSamp',L.sacSamp);
        MV{end+1} = mvKeep; %#ok<AGROW>
    end
    fprintf('  movie %d: %d saccades (pool now %d)\n', mv, L.nSac, nSacTotal);
end
assert(~isempty(chanList), 'No movies processed successfully.');
fprintf('PASS 1 done. Pooled saccades: %d across %d movies\n', nSacTotal, nMovies);

%% Collapse pooled SUMS -> power / ITPC timecourses ------------------------
% power = powSum / N  (mean z-power over pooled trials, theta-averaged)
% ITPC  = mean_f |phasorSum(:,f)| / N   (per-freq phase-locking, averaged over
%         theta freqs) -- identical to computing on all pooled trials at once.
R = struct();
for m = 1:numel(methodNames)
    nm = methodNames{m};
    for kc = 1:numel(chanList)
        N = POOL.(nm).n(kc);
        if N == 0
            R.(nm).pow{kc}=nan(1,numel(win)); R.(nm).itpc{kc}=nan(1,numel(win)); continue;
        end
        R.(nm).pow{kc}  = POOL.(nm).powSum{kc} / N;
        itpcPerF = abs(POOL.(nm).phasorSum{kc}) / N;   % nTime x nThetaFreq
        R.(nm).itpc{kc} = mean(itpcPerF, 2)';          % 1 x nTime
    end
end

%% ---- Plot comparison: ONE FIGURE PER SHANK ------------------------------
methods = methodNames;   % for legend order
cols = struct('CMR',[0.2 0.5 0.2], 'WMREF',[0.2 0.4 0.8], 'BIP',[0.5 0.2 0.6]);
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
            if POOL.wvN(kc)==0, title(ax,[chanList{kc} ' (missing)']); continue; end
            yyaxis(ax,'left');  plot(ax, tt, POOL.bbSum{kc}/POOL.wvN(kc), 'Color',[0.6 0.6 0.6],'LineWidth',1); ylabel(ax,'bb (\muV)');
            yyaxis(ax,'right'); plot(ax, tt, POOL.thSum{kc}/POOL.wvN(kc), 'k','LineWidth',1.6); ylabel(ax,'\theta (\muV)');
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
    % Which contacts feed the bootstrap. Empty -> all loaded contacts.
    if isempty(bootstrapContactSet)
        bootMask = true(numel(chanList),1);
        bootTag  = sprintf('%d contacts (all)', numel(chanList));
    else
        bootMask = ismember(chanList, bootstrapContactSet);
        missing  = setdiff(bootstrapContactSet, chanList);
        if ~isempty(missing)
            warning('bootstrapContactSet: %d name(s) not in chanList and skipped: %s', ...
                numel(missing), strjoin(missing, ', '));
        end
        bootTag = sprintf('%d of %d requested contacts', nnz(bootMask), numel(bootstrapContactSet));
        fprintf('  bootstrap restricted to: %s\n', strjoin(chanList(bootMask), ', '));
    end
    fh = figure('Color','w','Position',[80 80 520 260*numel(baselines)], ...
        'Name','local vs common-mode: bipolar minus reference (pooled)');
    tl = tiledlayout(numel(baselines),1,'Padding','compact','TileSpacing','compact');
    for bi = 1:numel(baselines)
        refName = baselines{bi};
        d = nan(numel(chanList),1);
        for kc = 1:numel(chanList)
            if ~bootMask(kc), continue; end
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
    title(tl, sprintf('%s %s - local vs common-mode (post-saccade %.0f-%.0f ms, %s, N=%d saccades)', ...
        subID, poolTag, localWin(1)*1000, localWin(2)*1000, bootTag, nSacTotal),'Interpreter','none');
    exportFig(fh, fullfile(outDir, sprintf('%s_%s_local_vs_common.png', subID, poolTag)));
    fprintf('  local-vs-common-mode (pooled): BIP<ref (negative) = common-mode; straddles 0 = local.\n');
end

%% ---- Time-frequency diagnostic: power + ITPC, CMR vs bipolar ------------
% The decisive "real oscillation vs onset transient" check. Accumulates a
% saccade-locked TFR (running sums over trials, memory-safe) for each target
% channel under CMR and bipolar, then plots power and ITPC maps side by side.
if plotTFR && ~isempty(tfrChannels)
    % log-spaced display frequencies
    tfrFreqs = logspace(log10(tfrFreqRange(1)), log10(tfrFreqRange(2)), tfrNumFreq);
    nF = numel(tfrFreqs); nTt = numel(win);
    baseMaskT = tt>=baselineWin(1) & tt<=baselineWin(2);

    % Accumulator for saving TFR arrays into the .mat (used by make_slide_figures).
    % One cell per tfrChannels entry; empty if that method/channel had no data.
    Tfr = struct();
    Tfr.freqs     = tfrFreqs;
    Tfr.t         = tt;
    Tfr.channels  = tfrChannels;
    Tfr.numCycles = tfrNumCycles;
    Tfr.CMR.pow   = cell(1, numel(tfrChannels));
    Tfr.CMR.itpc  = cell(1, numel(tfrChannels));
    Tfr.BIP.pow   = cell(1, numel(tfrChannels));
    Tfr.BIP.itpc  = cell(1, numel(tfrChannels));

    for cyc = tfrCyclesList
    for t = 1:numel(tfrChannels)
        ch = tfrChannels{t};
        % running sums per method: power (z accumulation) + unit phasors
        A = struct();
        for nm = {'CMR','BIP'}
            A.(nm{1}).powSum = zeros(nF, nTt);
            A.(nm{1}).phSum  = complex(zeros(nF, nTt));
            A.(nm{1}).n      = 0;
        end
        for mi = 1:numel(MV)
            L = MV{mi}; if ~isfield(L,'tfrCMR'), continue; end
            ss = L.sacSamp;
            src = {'CMR', L.tfrCMR{t}; 'BIP', L.tfrBIP{t}};
            for s = 1:size(src,1)
                nm = src{s,1}; sig = src{s,2};
                if isempty(sig), continue; end
                [ps, phs, nn] = tfrEpochs(sig, fs, ss, win, tfrFreqs, cyc, baseMaskT);
                A.(nm).powSum = A.(nm).powSum + ps;
                A.(nm).phSum  = A.(nm).phSum  + phs;
                A.(nm).n      = A.(nm).n + nn;
            end
        end
        haveCMR = A.CMR.n>0; haveBIP = A.BIP.n>0;
        if ~haveCMR && ~haveBIP
            warning('TFR: channel %s not found under CMR or BIP; skipping.', ch); continue;
        end

        % collapse to mean power (z) and ITPC
        POW = struct(); ITPC = struct();
        for nm = {'CMR','BIP'}
            if A.(nm{1}).n==0, continue; end
            POW.(nm{1})  = A.(nm{1}).powSum / A.(nm{1}).n;
            ITPC.(nm{1}) = abs(A.(nm{1}).phSum) / A.(nm{1}).n;
        end

        % stash into the Tfr accumulator for saving (leave empty if the method
        % had no data for this channel; make_slide_figures skips empties).
        % Only the canonical-cycles pass is stored, so the .mat carries one
        % consistent TFR per channel regardless of how many cycles the sweep runs.
        if cyc == tfrNumCycles
            if isfield(POW,'CMR'),  Tfr.CMR.pow{t}  = POW.CMR;  end
            if isfield(ITPC,'CMR'), Tfr.CMR.itpc{t} = ITPC.CMR; end
            if isfield(POW,'BIP'),  Tfr.BIP.pow{t}  = POW.BIP;  end
            if isfield(ITPC,'BIP'), Tfr.BIP.itpc{t} = ITPC.BIP; end
        end

        % ITPC chance floor + Rayleigh p<0.05 line for annotation
        Nt = max([A.CMR.n, A.BIP.n]);
        itpcFloor = sqrt(pi)/2/sqrt(Nt);
        itpc05    = sqrt(5.991/(2*Nt));

        % ---- figure: 2 rows (power, ITPC) x 2 cols (CMR, BIP) ----
        fh = figure('Color','w','Position',[80 80 1250 900]);
        tl = tiledlayout(fh, 2, 2, 'Padding','compact','TileSpacing','compact');
        methodsHere = {'CMR','BIP'};
        % shared color scaling within each row
        powAll = []; for nm=methodsHere, if isfield(POW,nm{1}), powAll=[powAll; POW.(nm{1})(:)]; end, end %#ok<AGROW>
        itpAll = []; for nm=methodsHere, if isfield(ITPC,nm{1}), itpAll=[itpAll; ITPC.(nm{1})(:)]; end, end %#ok<AGROW>
        powCL = [ -max(abs(powAll)) max(abs(powAll)) ]; if any(~isfinite(powCL)), powCL=[-1 1]; end
        itpCL = [ 0 max(itpAll) ]; if any(~isfinite(itpCL))||itpCL(2)==0, itpCL=[0 0.1]; end

        for c = 1:2
            nm = methodsHere{c};
            % POWER (row 1)
            ax = nexttile(tl, c);
            if isfield(POW,nm)
                imagesc(ax, tt, 1:nF, POW.(nm)); axis(ax,'xy'); setclim(ax, powCL);
                colormap(ax, redblue()); tfrYAxis(ax, tfrFreqs);
                hold(ax,'on'); xline(ax,0,'k:','LineWidth',1); bandLines(ax, tfrFreqs, thetaBand);
                cb=colorbar(ax); cb.Label.String='power (z vs baseline)';
            else, axis(ax,'off'); end
            title(ax, sprintf('%s  -  %s power', ch, nm),'FontName','Arial','FontWeight','bold','Interpreter','none');
            % ITPC (row 2)
            ax = nexttile(tl, 2+c);
            if isfield(ITPC,nm)
                imagesc(ax, tt, 1:nF, ITPC.(nm)); axis(ax,'xy'); setclim(ax, itpCL);
                colormap(ax, hotmap()); tfrYAxis(ax, tfrFreqs);
                hold(ax,'on'); xline(ax,0,'k:','LineWidth',1); bandLines(ax, tfrFreqs, thetaBand);
                cb=colorbar(ax); cb.Label.String='ITPC';
            else, axis(ax,'off'); end
            title(ax, sprintf('%s  -  %s ITPC', ch, nm),'FontName','Arial','FontWeight','bold','Interpreter','none');
            xlabel(ax,'time from saccade onset (s)','FontName','Arial');
        end
        title(tl, sprintf('%s %s  -  %s  (%d cyc, N=%d)   ITPC floor %.3f, p<.05 %.3f', ...
            subID, poolTag, ch, cyc, Nt, itpcFloor, itpc05), ...
            'FontName','Arial','FontWeight','bold','Interpreter','none');
        exportFig(fh, fullfile(outDir, sprintf('%s_%s_tfr_%s_cyc%d.png', ...
            subID, poolTag, matlab.lang.makeValidName(ch), cyc)));
        fprintf('  TFR %s (%d cyc): rhythm = horizontal theta band extended in time; spike = vertical broadband streak at t=0.\n', ch, cyc);
    end
    end
end

% Assemble the save list. Tfr is only present if plotTFR ran; adding it
% conditionally lets make_slide_figures pick it up when available but leaves
% older-style saves valid. -v7.3 for headroom if more TFR channels are added.
saveVars = {'R','chanList','tt','thetaBand','moviesToPool','perMovieN','nSacTotal'};
if exist('Tfr','var'), saveVars{end+1} = 'Tfr'; end
save(fullfile(outDir, sprintf('%s_%s_pooled_compare.mat', subID, poolTag)), ...
    saveVars{:}, '-v7.3');
fprintf('Done. Pooled comparison figures in %s\n', outDir);

%% ======================= local functions ================================
function L = loadMovieData(subID, block, movieNum, taskDir, timesDir, fixDir, ...
        shanks, wmRef, applyNotch, thetaBand, freqs, thetaMask, nCycles, ...
        epochWin, baselineWin, isiGate, tfrChannels)
% PASS 1 for one movie: load EDF, apply CMR/WMREF/BIP, epoch+normalize those
% within-movie, and return the per-movie running sums. Returns [] if the movie
% can't load.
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
% symmetric ISI gate: preceding AND following neighbour both >= isiGate
[edfSecSorted, ord] = sort(edfSec);
isiPre  = [inf;  diff(edfSecSorted)];
isiPost = [diff(edfSecSorted); inf];
keepIsi = isiPre >= isiGate & isiPost >= isiGate;
sacSamp = sacSamp(ord(keepIsi));
fprintf('  movie %d: ISI gate %.0f ms both sides kept %d/%d saccades\n', ...
    movieNum, isiGate*1000, sum(keepIsi), numel(edfSec));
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
L.sacSamp = sacSamp;    % needed by the per-channel TFR section (via MV)

% epoch all three methods now -> store SUMS + counts (memory-safe)
mm = {'CMR',datCMR,labCMR; 'WMREF',datWM,labWM; 'BIP',datBIP,labBIP};
nTh = sum(thetaMask);
for m = 1:size(mm,1)
    nm = mm{m,1}; dat = mm{m,2}; lab = mm{m,3};
    L.(nm).powSum    = cell(1,numel(chanList));
    L.(nm).phasorSum = cell(1,numel(chanList));
    L.(nm).n         = zeros(1,numel(chanList));
    for kc = 1:numel(chanList)
        if strcmp(nm,'BIP'), ci = find(startsWith(lab, [chanList{kc} '-']),1);
        else,                ci = find(strcmp(lab, chanList{kc}),1); end
        if isempty(ci)
            L.(nm).powSum{kc}=zeros(1,numel(win)); L.(nm).phasorSum{kc}=zeros(numel(win),nTh); L.(nm).n(kc)=0; continue;
        end
        [ps, phs, nn] = thetaEpochs(dat(ci,:), fs, sacSamp, win, freqs, nCycles, baseMask, thetaMask);
        L.(nm).powSum{kc}    = ps;
        L.(nm).phasorSum{kc} = phs;
        L.(nm).n(kc)         = nn;
    end
end

% waveform SUMS from CMR: broadband + theta-filtered (per movie)
[zt,pt,kt] = butter(4, thetaBand/(fs/2), 'bandpass'); [sosT,gT] = zp2sos(zt,pt,kt);
L.bbSum = cell(1,numel(chanList)); L.thSum = cell(1,numel(chanList)); L.wvN = zeros(1,numel(chanList));
for kc = 1:numel(chanList)
    ci = find(strcmp(labCMR, chanList{kc}),1);
    if isempty(ci), L.bbSum{kc}=zeros(1,numel(win)); L.thSum{kc}=zeros(1,numel(win)); L.wvN(kc)=0; continue; end
    sig = datCMR(ci,:); thf = filtfilt(sosT,gT,sig);
    bbAcc = zeros(1,numel(win)); thAcc = zeros(1,numel(win));
    for j=1:numel(sacSamp), bbAcc=bbAcc+sig(sacSamp(j)+win); thAcc=thAcc+thf(sacSamp(j)+win); end
    L.bbSum{kc}=bbAcc; L.thSum{kc}=thAcc; L.wvN(kc)=numel(sacSamp);
end

% For the TFR diagnostic we need the CONTINUOUS wideband signal (not theta sums)
% for a few target channels, under CMR and bipolar. Stash just those rows here
% (tiny: a handful of channels x movie length). Empty tfrChannels -> skip.
L.tfrChannels = tfrChannels;
if ~isempty(tfrChannels)
    L.tfrCMR = cell(1,numel(tfrChannels));   % continuous CMR row per target
    L.tfrBIP = cell(1,numel(tfrChannels));   % continuous bipolar row per target
    for t = 1:numel(tfrChannels)
        ch = tfrChannels{t};
        ic = find(strcmp(labCMR, ch),1);
        if ~isempty(ic), L.tfrCMR{t} = datCMR(ic,:); end
        ib = find(startsWith(labBIP, [ch '-']),1);   % bipolar pair anchored at this contact
        if ~isempty(ib), L.tfrBIP{t} = datBIP(ib,:); end
    end
end
end

function [powSum, phasorSum, nTr] = thetaEpochs(sig, fs, sacSamp, win, freqs, nCyc, baseMask, thetaMask)
% Memory-safe: returns the SUM over trials of z-scored theta power (1 x nTime,
% averaged over theta freqs) and the SUM over trials of unit phasors per freq
% (nTime x nThetaFreq), plus the trial count. These sums pool additively across
% movies; the caller forms means (power = powSum/N) and ITPC (=|phasorSum|/N per
% freq, then mean over freqs). Never stores per-trial data, so memory is constant
% in trial count.
nT = numel(win); nTr = numel(sacSamp); tf = find(thetaMask); nTf = numel(tf);
powSum    = zeros(1, nT);
phasorSum = zeros(nT, nTf);
for kk = 1:nTf
    f = freqs(tf(kk));
    an = morletConv(sig, fs, f, nCyc);
    ep = zeros(nTr, nT);
    for j=1:nTr, ep(j,:) = an(sacSamp(j)+win); end
    pw = abs(ep).^2;
    b = mean(pw(:,baseMask),2); s = std(pw(:,baseMask),0,2); s(s==0)=1;
    zpw = (pw - b)./s;                       % nTr x nT, z-scored this movie
    powSum = powSum + sum(zpw, 1)/nTf;       % accumulate mean-over-freq contribution
    unit = ep ./ max(abs(ep), eps);          % nTr x nT, unit magnitude (phase only)
    phasorSum(:,kk) = sum(unit, 1).';        % sum over trials -> nT x 1
end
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

function [powSum, phSum, nTr] = tfrEpochs(sig, fs, sacSamp, win, tfrFreqs, nCyc, baseMask)
% Memory-safe TFR for one continuous channel/movie. Returns running SUMS over
% trials of (a) z-scored power per freq (nFreq x nTime) and (b) unit phasors
% (nFreq x nTime, complex). Same per-trial per-freq baseline z-scoring as the
% theta analysis (thetaEpochs), so map units match the timecourse figures.
nF = numel(tfrFreqs); nT = numel(win); nTr = numel(sacSamp);
powSum = zeros(nF, nT); phSum = complex(zeros(nF, nT));
for kf = 1:nF
    an = morletConv(sig, fs, tfrFreqs(kf), nCyc);
    ep = zeros(nTr, nT);
    for j = 1:nTr, ep(j,:) = an(sacSamp(j)+win); end
    pw = abs(ep).^2;
    b = mean(pw(:,baseMask),2); s = std(pw(:,baseMask),0,2); s(s==0)=1;
    zpw = (pw - b)./s;                          % nTr x nT, z vs this trial's baseline
    powSum(kf,:) = sum(zpw, 1);                 % sum over trials
    unit = ep ./ max(abs(ep), eps);
    phSum(kf,:) = sum(unit, 1);                 % sum of unit phasors over trials
end
end

function tfrYAxis(ax, tfrFreqs)
% label a log-spaced frequency axis with a few real Hz ticks
nF = numel(tfrFreqs);
targets = [2 4 6 8 10 15 20 30];
targets = targets(targets>=min(tfrFreqs) & targets<=max(tfrFreqs));
[~, ix] = arrayfun(@(tf) min(abs(tfrFreqs-tf)), targets);
set(ax,'YTick',ix,'YTickLabel',compose('%g',round(tfrFreqs(ix))));
ylabel(ax,'frequency (Hz)','FontName','Arial');
set(ax,'FontName','Arial');
end

function bandLines(ax, tfrFreqs, band)
% dashed horizontal lines bounding the theta band on the log-freq index axis
for e = band
    [~, iy] = min(abs(tfrFreqs - e));
    yline(ax, iy, '--', 'Color',[0.2 0.2 0.2], 'LineWidth', 1.2);
end
end

function setclim(ax, lims)
% color-limits, version-independent: set the axes property directly, which
% avoids both caxis (removed in newer MATLAB) and clim signature differences.
if any(~isfinite(lims)) || lims(1)>=lims(2), return; end
set(ax, 'CLim', lims);
end

function cm = hotmap()
% sequential dark-to-bright map for ITPC (0..max), no toolbox dependency
n = 256; h = linspace(0,1,n)';
r = min(1, 1.5*h);
g = max(0, min(1, 1.5*h-0.4));
b = max(0, min(1, 1.5*h-0.8));
cm = [r g b];
end


function cm = redblue()
% simple blue-white-red diverging colormap (no toolbox dependency)
n = 256; h = linspace(0,1,n)';
r = min(1, 2*h); b = min(1, 2*(1-h)); g = 1 - abs(2*h-1);
cm = [r g b];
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
