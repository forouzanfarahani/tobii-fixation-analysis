function [tobii_ts, movie_dur_s] = loadTobiiTimestamps(logPath, tableVar, colName)
%LOADTOBIITIMESTAMPS  Load movie-frame Tobii timestamps + movie duration.
%
%   tobii_ts               = loadTobiiTimestamps(logPath)
%   [tobii_ts, movie_dur_s] = loadTobiiTimestamps(logPath, tableVar, colName)
%
%   Returns the per-frame Tobii SYSTEM-clock timestamps (microseconds), in the
%   same clock as GazeData.SystemTimeStamp, read from the timing table:
%
%       log.<tableVar>.<colName>     default: timing.TOBII_system_time
%
%   In this task the column is logged only on trigger frames (~once per
%   second), so most rows are NaN. NaNs are dropped and the result sorted.
%   tobii_ts(1) is movie onset (frame 1). Because triggers are ~1 Hz,
%   tobii_ts(end) is the LAST trigger frame, not the last movie frame -- it can
%   sit up to ~1 s before the true end. Use movie_dur_s (from cfg.movie) to
%   define the crop end as onset + duration instead of relying on tobii_ts(end).
%
%   OUTPUTS
%     tobii_ts    : sorted valid timestamps (microseconds).
%     movie_dur_s : movie duration in seconds from cfg.movie.duration, or
%                   framecount/fps as a fallback, or NaN if unavailable.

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

% ---- Movie duration from cfg (for a robust crop end) ---------------------
movie_dur_s = NaN;
if nargout > 1 && ismember('cfg', vars)
    try
        C = load(logPath, 'cfg');
        mv = C.cfg.movie;
        if isfield(mv, 'duration') && ~isempty(mv.duration) && isfinite(mv.duration)
            movie_dur_s = double(mv.duration);
        elseif isfield(mv, 'framecount') && isfield(mv, 'fps') && mv.fps > 0
            movie_dur_s = double(mv.framecount) / double(mv.fps);
        end
    catch
        % leave as NaN; caller falls back to tobii_ts(end)
    end
end

end
