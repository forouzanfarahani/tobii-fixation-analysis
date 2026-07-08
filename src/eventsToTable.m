function events = eventsToTable(cleanTable, clean, tobii_ts, fs)
%EVENTSTOTABLE  Tidy fixation/saccade events with real timing.
%
%   events = eventsToTable(cleanTable, clean, tobii_ts, fs)
%
%   Converts ClusterFix sample-index events (after cleanEventsByBlink) into a
%   long table with one row per event and timing in usable units. Rows are
%   sorted in temporal order (by onset).
%
%   COLUMNS
%     sub_id, exp_id        identifiers (carried from the gaze table)
%     type                  "fixation" or "saccade"
%     start_idx, end_idx    sample indices into cleanTable
%     start_tobii_us        absolute Tobii system time at onset  (microseconds)
%     end_tobii_us          absolute Tobii system time at offset  (microseconds)
%     start_s, end_s        time relative to movie onset (tobii_ts(1)), seconds
%     dur_ms                duration = (end_idx-start_idx+1)/fs*1000
%     x, y                  fixation mean position (NaN for saccades)
%     start_x, start_y      saccade start position (NaN for fixations)
%     end_x, end_y          saccade end position   (NaN for fixations)
%     amplitude             saccade amplitude (same units as x/y; NaN for fix)
%     split                 true if a fixation was cut by a blink (false for sac)
%
%   Units of position/amplitude match the pipeline (pixels by default, or dva
%   if preprocessForClusterFix was run with 'ToDVA', true).

ts    = double(cleanTable.timestamp);
xp    = cleanTable.x_proc;
yp    = cleanTable.y_proc;
onset = tobii_ts(1);

% identifiers (constant within a movie)
if ismember('sub_id', cleanTable.Properties.VariableNames)
    subid = cleanTable.sub_id(1); else, subid = "";
end
if ismember('exp_id', cleanTable.Properties.VariableNames)
    expid = cleanTable.exp_id(1); else, expid = "";
end

% ---- Fixations -----------------------------------------------------------
ft = clean.fixationtimes;
F  = size(ft,2);
fS = ft(1,:).'; fE = ft(2,:).';
fx = clean.fixations(1,:).'; fy = clean.fixations(2,:).';
if isfield(clean,'fixation_split') && ~isempty(clean.fixation_split)
    fsplit = logical(clean.fixation_split(:));
else
    fsplit = false(F,1);
end
Tfix = makeRows("fixation", fS, fE, fx, fy, ...
    nan(F,1), nan(F,1), nan(F,1), nan(F,1), nan(F,1), fsplit);

% ---- Saccades ------------------------------------------------------------
st = clean.saccadetimes;
S  = size(st,2);
sS = st(1,:).'; sE = st(2,:).';
sxa = xp(sS); sya = yp(sS); sxb = xp(sE); syb = yp(sE);
amp = hypot(sxb - sxa, syb - sya);
Tsac = makeRows("saccade", sS, sE, nan(S,1), nan(S,1), ...
    sxa, sya, sxb, syb, amp, false(S,1));

% ---- Combine + sort by onset --------------------------------------------
events = [Tfix; Tsac];
if ~isempty(events)
    events = sortrows(events, 'start_idx');
end

    function T = makeRows(typeStr, sIdx, eIdx, mx, my, xa, ya, xb, yb, a, sp)
        m = numel(sIdx);
        T = table( ...
            repmat(string(subid), m, 1), ...
            repmat(string(expid), m, 1), ...
            repmat(string(typeStr), m, 1), ...
            double(sIdx), double(eIdx), ...
            ts(sIdx), ts(eIdx), ...
            (ts(sIdx)-onset)/1e6, (ts(eIdx)-onset)/1e6, ...
            (double(eIdx)-double(sIdx)+1)/fs*1000, ...
            mx, my, xa, ya, xb, yb, a, sp, ...
            'VariableNames', {'sub_id','exp_id','type','start_idx','end_idx', ...
            'start_tobii_us','end_tobii_us','start_s','end_s','dur_ms', ...
            'x','y','start_x','start_y','end_x','end_y','amplitude','split'});
    end

end
