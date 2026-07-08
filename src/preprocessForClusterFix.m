function [eyedat, blink_mask, cleanTable] = preprocessForClusterFix(rawTable, tobii_ts, varargin)
%PREPROCESSFORCLUSTERFIX  Prepare a Tobii gaze table for ClusterFix.
%
%   [eyedat, blink_mask, cleanTable] = preprocessForClusterFix(rawTable, tobii_ts, ...)
%
%   Pipeline:
%     1. Crop to start PreStim seconds before the first movie timestamp
%        (tobii_ts(1)) and end at the last movie timestamp.
%     2. Keep data in PIXELS by default (set 'ToDVA', true for degrees).
%     3. Interpolate ALL missing-data gaps so ClusterFix receives one
%        continuous trace (it upsamples to 1000 Hz and its output indices
%        then map 1:1 back onto these samples).
%           - gaps  <  MaxInterpMs  : interpolated and KEPT as valid.
%           - gaps  >= MaxInterpMs  : interpolated too (so clustering is not
%                                     broken), but flagged in blink_mask so
%                                     overlapping events can be removed later
%                                     with cleanEventsByBlink.
%           - leading/trailing gaps : cannot be interpolated -> hold-filled
%                                     with the nearest valid sample and
%                                     flagged in blink_mask.
%
%   INPUTS
%     rawTable : table from gazeDataToTable (needs x, y, timestamp; 'distance'
%                used for default viewing distance when 'ToDVA' is true).
%     tobii_ts : movie-frame timestamps in the SAME clock/units as
%                rawTable.timestamp (Tobii system time, microseconds).
%
%   NAME-VALUE OPTIONS (defaults)
%     'PreStim'          0.2    seconds kept before tobii_ts(1)
%     'PostStim'         0      seconds kept after the movie end
%     'MovieDurationS'   NaN    if set, crop end = onset + duration (robust to
%                               the ~1 Hz TOBII_system_time logging). If NaN,
%                               falls back to tobii_ts(end).
%     'SampleRate'       120    Hz
%     'MaxInterpMs'      100    gaps >= this are flagged as blinks (ms)
%     'BlinkMarginMs'    0      also flag this much real data on each side of
%                               a long gap (eyelid artifact, ms)
%     'FillMethod'       'pchip' interior-gap interpolation method (passed to
%                               interp1). 'pchip' matches ClusterFix's internal
%                               fillmissing exactly; 'linear' is also common.
%     'ToDVA'            false  convert pixels -> degrees of visual angle
%     'ScreenWidthMM'    508    from log: cfg.disp.width
%     'ScreenHeightMM'   285    from log: cfg.disp.height
%     'ScreenWidthPx'    1920
%     'ScreenHeightPx'   1080
%     'ViewingDistanceMM'  []   [] -> median(rawTable.distance), else scalar mm
%     'BlinkOnsetOffset' []     Nx2 [onset offset] sample indices (into the
%                               cropped table) to force-flag as blinks, e.g.
%                               from Hershman et al. (2018). Added on top of
%                               the gap-duration rule.
%
%   OUTPUTS
%     eyedat     : 1x1 cell {[x;y]} continuous trace. Pass to
%                  ClusterFix(eyedat, 1/SampleRate).
%     blink_mask : logical N x 1, true where the sample is a flagged blink /
%                  long-gap / edge sample. Aligned 1:1 with ClusterFix output
%                  indices. Feed to cleanEventsByBlink.
%     cleanTable : cropped table with added columns x_proc, y_proc (the
%                  interpolated coords fed to ClusterFix; pixels unless
%                  'ToDVA' true) and blink (= blink_mask).
%
%   Example:
%     [eyedat, blink_mask, ct] = preprocessForClusterFix(rawTable, TOBII_Timestamp);
%     fixstats = ClusterFix(eyedat, 1/120);
%     clean    = cleanEventsByBlink(fixstats{1}, blink_mask, ...
%                                   [ct.x_proc, ct.y_proc].', 1/120);

% ---- Parse options --------------------------------------------------------
p = inputParser;
p.addParameter('PreStim', 0.2);
p.addParameter('PostStim', 0);
p.addParameter('MovieDurationS', NaN);   % if set, crop end = onset + duration
p.addParameter('SampleRate', 120);
p.addParameter('MaxInterpMs', 100);
p.addParameter('BlinkMarginMs', 0);
p.addParameter('FillMethod', 'pchip');   % interior-gap interpolation, matches ClusterFix
p.addParameter('ToDVA', false);
p.addParameter('ScreenWidthMM', 508);
p.addParameter('ScreenHeightMM', 285);
p.addParameter('ScreenWidthPx', 1920);
p.addParameter('ScreenHeightPx', 1080);
p.addParameter('ViewingDistanceMM', []);
p.addParameter('BlinkOnsetOffset', []);
p.parse(varargin{:});
opt = p.Results;
fs = opt.SampleRate;

% ---- 1. Crop window -------------------------------------------------------
% Start: PreStim before movie onset (first Tobii timestamp = frame 1).
% End:   onset + movie duration when known, since tobii_ts(end) is only the
%        last ~1 Hz trigger frame and can fall up to ~1 s short of the movie
%        end. Falls back to tobii_ts(end) if no duration is given.
tobii_ts = double(tobii_ts(:));
onset   = tobii_ts(1);
t_start = onset - opt.PreStim * 1e6;   % microseconds
if isfinite(opt.MovieDurationS)
    t_end = onset + opt.MovieDurationS * 1e6 + opt.PostStim * 1e6;
else
    t_end = tobii_ts(end) + opt.PostStim * 1e6;
end

ts = double(rawTable.timestamp);
keep = ts >= t_start & ts <= t_end;
if ~any(keep)
    error('preprocessForClusterFix:noOverlap', ...
        ['No gaze samples fall in the crop window. Check that tobii_ts is in ' ...
         'the same clock as rawTable.timestamp (Tobii system time, us).']);
end
cleanTable = rawTable(keep, :);

x = double(cleanTable.x);
y = double(cleanTable.y);
n = numel(x);

% ---- 2. Pixels -> degrees of visual angle (optional) ----------------------
if opt.ToDVA
    if isempty(opt.ViewingDistanceMM)
        if ismember('distance', cleanTable.Properties.VariableNames)
            D = median(cleanTable.distance, 'omitnan');
        else
            D = 600;
        end
        if ~isfinite(D) || D <= 0, D = 600; end
    else
        D = opt.ViewingDistanceMM;
    end
    mmpx_x = opt.ScreenWidthMM  / opt.ScreenWidthPx;
    mmpx_y = opt.ScreenHeightMM / opt.ScreenHeightPx;
    cx = opt.ScreenWidthPx / 2;
    cy = opt.ScreenHeightPx / 2;
    x = atand((x - cx) * mmpx_x / D);
    y = atand((y - cy) * mmpx_y / D);
end

% ---- 3. Missing-data runs -------------------------------------------------
missing = isnan(x) | isnan(y);

d = diff([false; missing(:); false]);
runStart = find(d == 1);
runEnd   = find(d == -1) - 1;
runLen   = runEnd - runStart + 1;

maxGapSamp = floor(opt.MaxInterpMs/1000 * fs);   % e.g. 100 ms @120Hz -> 12

blink   = false(n,1);   % samples to flag (long gaps + edges + margins)
isEdge  = (runStart == 1) | (runEnd == n);
isLong  = runLen >= maxGapSamp;

for i = 1:numel(runStart)
    if isEdge(i) || isLong(i)
        blink(runStart(i):runEnd(i)) = true;   % flag long + edge runs
    end
    % short interior runs are left unflagged (kept as valid after interp)
end

% Force-flag externally detected blinks (e.g. Hershman 2018)
if ~isempty(opt.BlinkOnsetOffset)
    bo = opt.BlinkOnsetOffset;
    for i = 1:size(bo,1)
        a = max(1, bo(i,1));  b = min(n, bo(i,2));
        blink(a:b) = true;
    end
end

% ---- 4. Interpolate -------------------------------------------------------
% Interior gaps (short AND long) -> interpolation from valid samples, using
% the SAME method as ClusterFix (pchip) so fills are identical to what
% ClusterFix's internal fillmissing would compute. Leading/trailing gaps ->
% nearest-valid hold (already flagged in blink).
valid = ~missing;
idx   = (1:n).';
interiorMissing = missing;
% exclude leading/trailing runs from interp (no anchor on one side)
for i = find(isEdge(:)')
    interiorMissing(runStart(i):runEnd(i)) = false;
end
if any(interiorMissing)
    x(interiorMissing) = interp1(idx(valid), x(valid), idx(interiorMissing), opt.FillMethod);
    y(interiorMissing) = interp1(idx(valid), y(valid), idx(interiorMissing), opt.FillMethod);
end
% hold-fill any remaining edge NaNs
x = fillmissing(x, 'nearest');
y = fillmissing(y, 'nearest');

% ---- 5. Blink margin (flag real samples adjacent to long gaps) ------------
marginSamp = round(opt.BlinkMarginMs/1000 * fs);
if marginSamp > 0
    grow = false(n,1);
    dd = diff([false; blink(:); false]);
    bStart = find(dd == 1);  bEnd = find(dd == -1) - 1;
    for i = 1:numel(bStart)
        a = max(1, bStart(i) - marginSamp);
        b = min(n, bEnd(i)   + marginSamp);
        grow(a:b) = true;
    end
    blink = blink | grow;
end

blink_mask = blink;

% ---- Output ---------------------------------------------------------------
eyedat = { [x.'; y.'] };
cleanTable.x_proc = x;
cleanTable.y_proc = y;
cleanTable.blink  = blink_mask;

nLong = sum(isLong & ~isEdge);
fprintf(['preprocessForClusterFix: %d samples (%.2f s) | %d long gaps ' ...
         '(>=%d ms) flagged | %.1f%% of samples flagged as blink.\n'], ...
    n, n/fs, nLong, opt.MaxInterpMs, 100*mean(blink_mask));

end
