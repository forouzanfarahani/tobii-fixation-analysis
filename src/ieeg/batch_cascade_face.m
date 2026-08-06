%% Batch driver for unfold_cascade_face
%
%  WHAT IT DOES
%  Runs unfold_cascade_face once per subject with a shared configuration,
%  catching failures so one bad subject cannot kill the run, and prints a
%  summary table at the end saying which subjects produced output and which
%  did not. Everything is also written to a diary log next to the results.
%
%  HOW IT TALKS TO THE SCRIPT
%  unfold_cascade_face.m opens with a guarded clear: if a variable named
%  BATCH exists it does NOT wipe the workspace, and after all its defaults
%  are set it copies any fields present in BATCH over them. So the contract
%  is one struct, set immediately before the call. Fields honoured:
%      subID, block, movies, referencing, nBoot, bootWorkers,
%      anatTargets, ridgeLambda, isiSplineDf
%  Anything not set keeps the script's own default, which means the script
%  stays the single source of truth for the model.
%
%  HOW TO USE IT
%  1. Fast pass. Leave BATCH_NBOOT = 0. This fits every subject once with no
%     bootstrap, a few minutes each, and exists to surface the failures
%     cheaply: missing triggers, no channels surviving the anatomy filter,
%     a subject whose EDF sampling rate does not match its trigger file.
%  2. Read the summary table. Fix whatever failed.
%  3. Set BATCH_NBOOT = 400 and run it again for the real bands.
%
%  Each iteration ends with clearvars, so no state leaks from one subject to
%  the next; a subject that errors halfway cannot contaminate the one after.
% -------------------------------------------------------------------------
clear; clc; close all;

BATCH_SUBS   = {'NY960'};
BATCH_BLOCK  = 2;
BATCH_MOVIES = [1 2 3];      % live action only
BATCH_NBOOT  = 400;            % 0 = fast pass. 400 for the real run.
BATCH_PREV   = true;         % add prevIsFace to the fixation kernel.
                             % true -> output stem gains '_prev', so it
                             % CANNOT overwrite the usePrevIsFace=false run.

% Bootstrap pool size. Passed through to unfold_cascade_face's bootWorkers,
% which otherwise hardcodes 6 and CLOSES AND RESIZES any pool you opened by
% hand -- so opening a 4-worker pool yourself does nothing. NY960 is the
% largest design in the batch (848 fixations x 28 contacts) and died twice at
% 6 workers: a multi-minute system-wide stall right after a checkpoint save,
% then 'client lost connection to worker N'. That is paging, not a clean OOM.
% 3 workers roughly doubles s/iter but halves the resident set. Set to 1 to
% force a serial bootstrap (~6x slower, but nothing can lose a worker).
%
% 2026-08-04 run 3: at 3 workers the stall got WORSE, not better -- all three
% workers hung an identical 11027 s (3.06 h) and then the machine recovered
% (solves back to ~1 s, further iterations completed) before the pool gave up
% with 'client lost connection to worker 2'. Recovery rules out an OOM kill,
% and fewer workers making it worse rules out paging. This is a machine-level
% freeze that outlives MATLAB's client<->worker heartbeat. Hence 1: parfor(...,0)
% runs as an ordinary loop with no pool, so there is no connection to lose.
%
% 2026-08-04 RESOLVED: root cause was Windows Modern Standby. The power plan
% had 'Sleep after' = 600 s on AC; a CPU-busy MATLAB does not assert a power
% request, so the box slept ~10 min after the last keypress, froze every worker
% at once, woke later, and the pool died on an expired heartbeat. Fixed with
% powercfg /change standby-timeout-ac 0 (verified 0x00000000). Back to 6.
BATCH_WORKERS = 6;
BATCH_OUTDIR = 'D:\Data\eyetracking_data\ieeg_hga_unfold_face';

if ~exist(BATCH_OUTDIR,'dir'), mkdir(BATCH_OUTDIR); end
logFile = fullfile(BATCH_OUTDIR, sprintf('batch_cascade_b%d_m%s_nboot%d_%s.log', ...
    BATCH_BLOCK, strjoin(string(BATCH_MOVIES),'-'), BATCH_NBOOT, ...
    datestr(now,'yyyymmdd_HHMMSS'))); %#ok<TNOW1,DATST>
diary(logFile); diary on;
fprintf('BATCH START  %s\n', datestr(now)); %#ok<TNOW1,DATST>
fprintf('  subjects : %s\n', strjoin(BATCH_SUBS,', '));
fprintf('  block %d, movies [%s], nBoot %d, prevIsFace %d\n\n', ...
    BATCH_BLOCK, strjoin(string(BATCH_MOVIES),' '), BATCH_NBOOT, BATCH_PREV);
fprintf('  bootstrap workers : %d\n\n', BATCH_WORKERS);

res = struct('sub',{},'status',{},'secs',{},'out',{},'msg',{});

for iSub = 1:numel(BATCH_SUBS)
    thisSub = BATCH_SUBS{iSub};
    fprintf('\n=============== [%d/%d] %s ===============\n', ...
        iSub, numel(BATCH_SUBS), thisSub);
    tSub = tic;
    outPath = ''; msg = '';
    try
        BATCH = struct('subID', thisSub, ...
                       'block',  BATCH_BLOCK, ...
                       'movies', BATCH_MOVIES, ...
                       'nBoot',  BATCH_NBOOT, ...
                       'usePrevIsFace', BATCH_PREV, ...
                       'bootWorkers',   BATCH_WORKERS);
        unfold_cascade_face;                     %#ok<*NASGU>
        if exist('outMat','var'), outPath = outMat; end
        st = 'OK';
    catch ME
        st  = 'FAIL';
        msg = ME.message;
        fprintf(2, '!! %s FAILED: %s\n', thisSub, msg);
        for k = 1:min(4, numel(ME.stack))
            fprintf(2, '     at %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
        end
    end
    res(end+1) = struct('sub', thisSub, 'status', st, ...
                        'secs', toc(tSub), 'out', outPath, 'msg', msg); %#ok<SAGROW>
    fprintf('--- %s %s in %.1f s\n', thisSub, st, res(end).secs);

    % wipe everything the fit left behind before the next subject
    % Regexp form on purpose. An explicit name list silently drops any NEW
    % BATCH_* constant, wiping it after subject 1 so every later subject
    % dies with 'Unrecognized variable' (2026-08-04, BATCH_PREV). Keep it
    % a pattern so adding a constant above is enough.
    clearvars -except -regexp ^BATCH_ ^logFile$ ^res$ ^iSub$
    close all;
end

%% Summary -----------------------------------------------------------------
fprintf('\n\n=================== BATCH SUMMARY ===================\n');
fprintf('%-8s %-5s %9s  %s\n', 'subject', 'stat', 'seconds', 'detail');
for i = 1:numel(res)
    if strcmp(res(i).status,'OK')
        [~,n,e] = fileparts(res(i).out);
        detail = [n e];
    else
        detail = res(i).msg;
    end
    fprintf('%-8s %-5s %9.1f  %s\n', res(i).sub, res(i).status, res(i).secs, detail);
end
nOK = sum(strcmp({res.status},'OK'));
fprintf('-----------------------------------------------------\n');
fprintf('%d/%d succeeded, total %.1f min\n', nOK, numel(res), sum([res.secs])/60);
if nOK < numel(res)
    fprintf(2, 'FIX THE FAILURES BEFORE RUNNING WITH nBoot > 0.\n');
end
diary off;
fprintf('Log -> %s\n', logFile);
