function out = processMovie(gazePath, varargin)
%PROCESSMOVIE  End-to-end fixation/saccade pipeline for one movie recording.
%
%   out = processMovie(gazePath, ...)
%
%   Chains:  gazeDataToTable -> loadTobiiTimestamps -> preprocessForClusterFix
%            -> ClusterFix -> cleanEventsByBlink -> save results + QC plot.
%
%   The gaze file and its log file may live in DIFFERENT folders. Give the log
%   location with 'LogDir' (a folder holding '<stem>_log.mat') or 'LogFile'
%   (an explicit path). If neither is given, the log is assumed to sit next to
%   the gaze file.
%
%   Already-processed movies are SKIPPED: if '<OutDir>/<stem>_fix.mat' exists
%   and 'Overwrite' is false (default), the saved result is loaded and
%   returned instead of recomputing. out.status is 'ok' or 'skipped'.
%
%   INPUT
%     gazePath : path to a single '*_gazedata.mat' file.
%
%   NAME-VALUE OPTIONS (defaults)
%     'LogDir'        ''          folder containing '<stem>_log.mat'
%     'LogFile'       ''          explicit log path (overrides LogDir)
%     'OutDir'        'results'   folder for saved .mat and QC .png
%     'Overwrite'     false       recompute even if a result already exists
%     'SampleRate'    120         Hz
%     'MakeQCPlot'    true         save a QC overlay figure
%     'TobiiTableVar' 'timing'    timing-table variable in the _log.mat
%     'TobiiTimeCol'  'TOBII_system_time'   timestamp column (microseconds)
%     'ScreenWidth'   1920        px (passed to gazeDataToTable)
%     'ScreenHeight'  1080        px
%   ...plus any preprocessForClusterFix option (PreStim, MaxInterpMs,
%      BlinkMarginMs, ToDVA, ViewingDistanceMM, BlinkOnsetOffset, ...).
%
%   OUTPUT (also saved to <OutDir>/<stem>_fix.mat)
%     out.rawTable, out.cleanTable, out.blink_mask, out.fixstats, out.clean,
%     out.tobii_ts, out.params, out.qcPlot, out.status

% ---- Options: split wrapper-specific from preprocess pass-through ---------
ip = inputParser; ip.KeepUnmatched = true;
ip.addParameter('LogDir', '');
ip.addParameter('LogFile', '');
ip.addParameter('OutDir', 'results');
ip.addParameter('Overwrite', false);
ip.addParameter('SampleRate', 120);
ip.addParameter('MakeQCPlot', true);
ip.addParameter('TobiiTableVar', 'timing');
ip.addParameter('TobiiTimeCol', 'TOBII_system_time');
ip.addParameter('ScreenWidth', 1920);
ip.addParameter('ScreenHeight', 1080);
ip.parse(varargin{:});
opt = ip.Results;
fs  = opt.SampleRate;

ppArgs = reshape([fieldnames(ip.Unmatched) struct2cell(ip.Unmatched)].', 1, []);
ppArgs = [ppArgs, {'SampleRate', fs, ...
                   'ScreenWidthPx', opt.ScreenWidth, 'ScreenHeightPx', opt.ScreenHeight}];

if exist(opt.OutDir, 'dir') ~= 7, mkdir(opt.OutDir); end
[~, name] = fileparts(gazePath);
name = regexprep(name, '_gazedata$', '');
resultPath = fullfile(opt.OutDir, [name '_fix.mat']);

% ---- Skip if already done ------------------------------------------------
if ~opt.Overwrite && exist(resultPath, 'file') == 2
    fprintf('processMovie: %s already done -> skipping (load existing).\n', name);
    out = load(resultPath);
    out.status = 'skipped';
    return;
end

fprintf('=== processMovie: %s ===\n', name);

% ---- Resolve the log file location ---------------------------------------
if ~isempty(opt.LogFile)
    logPath = opt.LogFile;
elseif ~isempty(opt.LogDir)
    logPath = fullfile(opt.LogDir, [name '_log.mat']);
else
    logPath = regexprep(gazePath, '_gazedata\.mat$', '_log.mat');  % same folder
end

% ---- 1. Extract ----------------------------------------------------------
rawTable = gazeDataToTable(gazePath, opt.ScreenWidth, opt.ScreenHeight);

% ---- 2. Timestamps -------------------------------------------------------
[tobii_ts, movie_dur_s] = loadTobiiTimestamps(logPath, opt.TobiiTableVar, opt.TobiiTimeCol);

% ---- 3. Preprocess -------------------------------------------------------
[eyedat, blink_mask, cleanTable] = preprocessForClusterFix(rawTable, tobii_ts, ...
    'MovieDurationS', movie_dur_s, ppArgs{:});

% ---- 4. ClusterFix -------------------------------------------------------
fixstatsAll = ClusterFix(eyedat, 1/fs);
fixstats    = fixstatsAll{1};

% ---- 5. Clean events by blink -------------------------------------------
xy    = [cleanTable.x_proc, cleanTable.y_proc].';
clean = cleanEventsByBlink(fixstats, blink_mask, xy, 1/fs);

% ---- 5b. Tidy events table with real timing ------------------------------
events = eventsToTable(cleanTable, clean, tobii_ts, fs);

% ---- 6. Assemble + save --------------------------------------------------
out = struct();
out.rawTable   = rawTable;
out.cleanTable = cleanTable;
out.blink_mask = blink_mask;
out.fixstats   = fixstats;
out.clean      = clean;
out.events     = events;
out.tobii_ts   = tobii_ts;
out.params     = opt;
out.qcPlot     = '';
out.status     = 'ok';

save(resultPath, '-struct', 'out');
writetable(events, fullfile(opt.OutDir, [name '_events.csv']));

% ---- 7. QC plot ----------------------------------------------------------
if opt.MakeQCPlot
    pngPath = fullfile(opt.OutDir, [name '_QC.png']);
    try
        qcPlotFixations(cleanTable, clean, fs, tobii_ts, pngPath, name, ...
                        opt.ScreenWidth, opt.ScreenHeight);
        out.qcPlot = pngPath;
        close(gcf);
    catch ME
        warning('processMovie:qc', 'QC plot failed: %s', ME.message);
    end
end

fprintf('=== done: %s -> %s ===\n', name, resultPath);

end
