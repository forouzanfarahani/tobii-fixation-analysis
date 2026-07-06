function out = processMovie(gazePath, varargin)
%PROCESSMOVIE  End-to-end fixation/saccade pipeline for one movie recording.
%
%   out = processMovie(gazePath, ...)
%
%   Chains:  gazeDataToTable -> loadTobiiTimestamps -> preprocessForClusterFix
%            -> ClusterFix -> cleanEventsByBlink -> save results + QC plot.
%
%   INPUT
%     gazePath : path to a single '*_gazedata.mat' file.
%
%   NAME-VALUE OPTIONS (defaults)
%     'OutDir'        'results'   folder for saved .mat and QC .png
%     'SampleRate'    120         Hz
%     'MakeQCPlot'    true        save a QC overlay figure
%     'TobiiTableVar' 'timing'    timing-table variable in the _log.mat
%     'TobiiTimeCol'  'TOBII_system_time'   timestamp column (microseconds)
%     'ScreenWidth'   1920        px (passed to gazeDataToTable)
%     'ScreenHeight'  1080        px
%   ...plus any preprocessForClusterFix option (PreStim, MaxInterpMs,
%      BlinkMarginMs, ToDVA, ViewingDistanceMM, BlinkOnsetOffset, ...), which
%      are forwarded through.
%
%   OUTPUT (also saved to <OutDir>/<name>_fix.mat)
%     out.rawTable    tidy per-sample table
%     out.cleanTable  cropped + interpolated table (x_proc, y_proc, blink)
%     out.blink_mask  logical mask of flagged samples
%     out.fixstats    raw ClusterFix output (fixationstats{1})
%     out.clean       blink-cleaned fixations/saccades
%     out.tobii_ts    movie-frame timestamps used
%     out.params      options used
%     out.qcPlot      path to the saved QC figure ('' if none)

% ---- Options: split wrapper-specific from preprocess pass-through ---------
ip = inputParser; ip.KeepUnmatched = true;
ip.addParameter('OutDir', 'results');
ip.addParameter('SampleRate', 120);
ip.addParameter('MakeQCPlot', true);
ip.addParameter('TobiiTableVar', 'timing');
ip.addParameter('TobiiTimeCol', 'TOBII_system_time');
ip.addParameter('ScreenWidth', 1920);
ip.addParameter('ScreenHeight', 1080);
ip.parse(varargin{:});
opt = ip.Results;
fs  = opt.SampleRate;

% forward the unmatched name-values to preprocessForClusterFix
ppArgs = reshape([fieldnames(ip.Unmatched) struct2cell(ip.Unmatched)].', 1, []);
% ensure SampleRate is passed through consistently
ppArgs = [ppArgs, {'SampleRate', fs, ...
                   'ScreenWidthPx', opt.ScreenWidth, 'ScreenHeightPx', opt.ScreenHeight}];

if exist(opt.OutDir, 'dir') ~= 7, mkdir(opt.OutDir); end
[~, name] = fileparts(gazePath);
name = regexprep(name, '_gazedata$', '');

fprintf('=== processMovie: %s ===\n', name);

% ---- 1. Extract ----------------------------------------------------------
rawTable = gazeDataToTable(gazePath, opt.ScreenWidth, opt.ScreenHeight);

% ---- 2. Timestamps -------------------------------------------------------
tobii_ts = loadTobiiTimestamps(gazePath, opt.TobiiTableVar, opt.TobiiTimeCol);

% ---- 3. Preprocess -------------------------------------------------------
[eyedat, blink_mask, cleanTable] = preprocessForClusterFix(rawTable, tobii_ts, ppArgs{:});

% ---- 4. ClusterFix -------------------------------------------------------
fixstatsAll = ClusterFix(eyedat, 1/fs);
fixstats    = fixstatsAll{1};

% ---- 5. Clean events by blink -------------------------------------------
xy    = [cleanTable.x_proc, cleanTable.y_proc].';
clean = cleanEventsByBlink(fixstats, blink_mask, xy, 1/fs);

% ---- 6. Assemble + save --------------------------------------------------
out = struct();
out.rawTable   = rawTable;
out.cleanTable = cleanTable;
out.blink_mask = blink_mask;
out.fixstats   = fixstats;
out.clean      = clean;
out.tobii_ts   = tobii_ts;
out.params     = opt;
out.qcPlot     = '';

save(fullfile(opt.OutDir, [name '_fix.mat']), '-struct', 'out');

% ---- 7. QC plot ----------------------------------------------------------
if opt.MakeQCPlot
    pngPath = fullfile(opt.OutDir, [name '_QC.png']);
    try
        qcPlotFixations(cleanTable, clean, fs, tobii_ts, pngPath, name);
        out.qcPlot = pngPath;
        close(gcf);
    catch ME
        warning('processMovie:qc', 'QC plot failed: %s', ME.message);
    end
end

fprintf('=== done: %s -> %s ===\n', name, fullfile(opt.OutDir, [name '_fix.mat']));

end
