function tobii_ts = loadTobiiTimestamps(gazePath, tableVar, colName)
%LOADTOBIITIMESTAMPS  Load movie-frame Tobii timestamps for one movie.
%
%   tobii_ts = loadTobiiTimestamps(gazePath)
%   tobii_ts = loadTobiiTimestamps(gazePath, tableVar, colName)
%
%   Returns the per-frame Tobii SYSTEM-clock timestamps (microseconds), in the
%   same clock as GazeData.SystemTimeStamp. The values are read from the timing
%   table in the matching '*_log.mat':
%
%       log.<tableVar>.<colName>     default: timing.TOBII_system_time
%
%   The column is logged only on a subset of frames (the rest are NaN), so
%   NaNs are dropped and the result is sorted. tobii_ts(1) is movie onset;
%   preprocessForClusterFix starts the crop 0.2 s before it.
%
%   INPUTS
%     gazePath : path to '*_gazedata.mat'. The log path is derived by
%                replacing '_gazedata.mat' with '_log.mat'.
%     tableVar : (optional) timing-table variable name. Default 'timing'.
%     colName  : (optional) timestamp column name. Default 'TOBII_system_time'.

if nargin < 2 || isempty(tableVar), tableVar = 'timing';            end
if nargin < 3 || isempty(colName),  colName  = 'TOBII_system_time'; end

% Candidate files: matching _log.mat, then the gaze file itself
logPath = regexprep(gazePath, '_gazedata\.mat$', '_log.mat');
candidates = unique({logPath, gazePath}, 'stable');

raw = [];
for c = 1:numel(candidates)
    f = candidates{c};
    if exist(f, 'file') ~= 2, continue; end
    vars = who('-file', f);
    if ~ismember(tableVar, vars), continue; end

    S = load(f, tableVar);
    T = S.(tableVar);
    if istable(T)
        if ~ismember(colName, T.Properties.VariableNames)
            error('loadTobiiTimestamps:noColumn', ...
                'Table "%s" in %s has no column "%s". Columns: %s', ...
                tableVar, f, colName, strjoin(T.Properties.VariableNames, ', '));
        end
        raw = T.(colName);
    else
        raw = T;   % allow a plain numeric vector fallback
    end
    break;
end

if isempty(raw)
    listAvailable(candidates, tableVar);
end

% Clean: numeric column, drop NaNs, sort
raw = double(raw(:));
tobii_ts = sort(raw(~isnan(raw)));

if isempty(tobii_ts)
    error('loadTobiiTimestamps:allNaN', ...
        'Column "%s" contained no valid (non-NaN) timestamps.', colName);
end

end

% -------------------------------------------------------------------------
function listAvailable(candidates, tableVar)
msg = sprintf('Could not find variable "%s" in any of:\n', tableVar);
for c = 1:numel(candidates)
    f = candidates{c};
    if exist(f,'file') == 2
        vars = who('-file', f);
        msg = [msg sprintf('  %s\n    contains: %s\n', f, strjoin(vars, ', '))]; %#ok<AGROW>
    else
        msg = [msg sprintf('  %s  (missing)\n', f)]; %#ok<AGROW>
    end
end
msg = [msg 'Pass the correct names via loadTobiiTimestamps(gazePath, tableVar, colName).'];
error('loadTobiiTimestamps:notFound', '%s', msg);
end
