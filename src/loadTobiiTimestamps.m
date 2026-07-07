function tobii_ts = loadTobiiTimestamps(logPath, tableVar, colName)
%LOADTOBIITIMESTAMPS  Load movie-frame Tobii timestamps from a log file.
%
%   tobii_ts = loadTobiiTimestamps(logPath)
%   tobii_ts = loadTobiiTimestamps(logPath, tableVar, colName)
%
%   Returns the per-frame Tobii SYSTEM-clock timestamps (microseconds), in the
%   same clock as GazeData.SystemTimeStamp, read from the timing table:
%
%       log.<tableVar>.<colName>     default: timing.TOBII_system_time
%
%   The column is logged only on a subset of frames (the rest are NaN), so
%   NaNs are dropped and the result is sorted. tobii_ts(1) is movie onset;
%   preprocessForClusterFix starts the crop 0.2 s before it.
%
%   INPUTS
%     logPath  : full path to the '*_log.mat' file.
%     tableVar : (optional) timing-table variable name. Default 'timing'.
%     colName  : (optional) timestamp column name. Default 'TOBII_system_time'.

if nargin < 2 || isempty(tableVar), tableVar = 'timing';            end
if nargin < 3 || isempty(colName),  colName  = 'TOBII_system_time'; end

if exist(logPath, 'file') ~= 2
    error('loadTobiiTimestamps:noLog', 'Log file not found: %s', logPath);
end

vars = who('-file', logPath);
if ~ismember(tableVar, vars)
    error('loadTobiiTimestamps:notFound', ...
        'Variable "%s" not in %s. Contains: %s', ...
        tableVar, logPath, strjoin(vars, ', '));
end

S = load(logPath, tableVar);
T = S.(tableVar);
if istable(T)
    if ~ismember(colName, T.Properties.VariableNames)
        error('loadTobiiTimestamps:noColumn', ...
            'Table "%s" has no column "%s". Columns: %s', ...
            tableVar, colName, strjoin(T.Properties.VariableNames, ', '));
    end
    raw = T.(colName);
else
    raw = T;   % allow a plain numeric vector fallback
end

raw = double(raw(:));
tobii_ts = sort(raw(~isnan(raw)));

if isempty(tobii_ts)
    error('loadTobiiTimestamps:allNaN', ...
        'Column "%s" contained no valid (non-NaN) timestamps.', colName);
end

end
