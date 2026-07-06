function clean = cleanEventsByBlink(fixstat, blink_mask, xy, samprate, varargin)
%CLEANEVENTSBYBLINK  Remove/split ClusterFix events that overlap blink samples.
%
%   clean = cleanEventsByBlink(fixstat, blink_mask, xy, samprate, ...)
%
%   Runs AFTER ClusterFix. Because preprocessForClusterFix interpolated every
%   gap, ClusterFix's fixationtimes/saccadetimes are in the same sample-index
%   space as blink_mask and xy (no leading-NaN offset). This function then:
%
%     * SACCADES : any saccade whose [start:end] touches a blink sample is
%                  removed entirely (a saccade through interpolated data is an
%                  artifact, and cannot be meaningfully split).
%     * FIXATIONS: a fixation overlapping blink samples is split into its
%                  contiguous VALID sub-runs. Each valid sub-run that still
%                  meets MinFixMs becomes a fixation with a recomputed mean
%                  position; the blink portion is discarded. Fixations with no
%                  blink overlap pass through unchanged.
%
%   INPUTS
%     fixstat    : one element of the ClusterFix output cell, i.e.
%                  fixationstats{k}. Uses .fixationtimes and .saccadetimes
%                  (2 x M, each column [start; end] in sample indices).
%     blink_mask : logical N x 1 from preprocessForClusterFix.
%     xy         : 2 x N original-rate coordinates [x_proc; y_proc], used to
%                  recompute mean fixation positions for split fixations.
%     samprate   : sampling rate in SECONDS (e.g. 1/120), same as passed to
%                  ClusterFix.
%
%   NAME-VALUE OPTIONS (defaults)
%     'MinFixMs'  25   drop split fixation parts shorter than this (ms).
%                      (Matches ClusterFix's own 25 ms fixation threshold.)
%
%   OUTPUT (struct 'clean')
%     .fixationtimes   2 x F  cleaned fixation [start;end] indices
%     .fixations       2 x F  mean [x;y] per cleaned fixation
%     .fixation_split  1 x F  logical, true if this fixation was cut by a blink
%     .saccadetimes    2 x S  saccades with NO blink overlap
%     .removed_saccades  count of saccades dropped
%     .removed_fixations count of fixation parts dropped (too short / all blink)
%     .blink_mask      the mask used (passthrough, for record)
%
%   NOTE: cluster-parameter fields (FixationClusterValues etc.) are not
%   recomputed for split fixations and are omitted here. Mean position and
%   timing -- the fields most analyses use -- are recomputed correctly.

ip = inputParser;
ip.addParameter('MinFixMs', 25);
ip.parse(varargin{:});
minFixSamp = max(1, round(ip.Results.MinFixMs/1000 / samprate));

blink_mask = logical(blink_mask(:));
N = numel(blink_mask);

fixT = fixstat.fixationtimes;
sacT = fixstat.saccadetimes;

% ---- Saccades: drop any that overlap a blink ------------------------------
keepSac = true(1, size(sacT,2));
for j = 1:size(sacT,2)
    a = max(1, sacT(1,j));  b = min(N, sacT(2,j));
    if a <= b && any(blink_mask(a:b))
        keepSac(j) = false;
    end
end
clean.saccadetimes   = sacT(:, keepSac);
clean.removed_saccades = sum(~keepSac);

% ---- Fixations: split at blink boundaries ---------------------------------
newTimes = [];
newMean  = [];
newSplit = [];
removedFix = 0;

for j = 1:size(fixT,2)
    a = max(1, fixT(1,j));  b = min(N, fixT(2,j));
    if a > b, continue; end
    seg = ~blink_mask(a:b);            % valid samples within this fixation

    if all(seg)
        % no overlap -> keep intact
        newTimes(:,end+1) = [a; b];          %#ok<AGROW>
        newMean(:,end+1)  = [mean(xy(1,a:b), 'omitnan'); ...
                             mean(xy(2,a:b), 'omitnan')]; %#ok<AGROW>
        newSplit(end+1)   = false;           %#ok<AGROW>
        continue;
    end

    % find contiguous valid sub-runs inside [a:b]
    dd = diff([false; seg(:); false]);
    subStart = find(dd == 1);
    subEnd   = find(dd == -1) - 1;
    for s = 1:numel(subStart)
        s0 = a + subStart(s) - 1;
        s1 = a + subEnd(s)   - 1;
        if (s1 - s0 + 1) >= minFixSamp
            newTimes(:,end+1) = [s0; s1];    %#ok<AGROW>
            newMean(:,end+1)  = [mean(xy(1,s0:s1), 'omitnan'); ...
                                 mean(xy(2,s0:s1), 'omitnan')]; %#ok<AGROW>
            newSplit(end+1)   = true;        %#ok<AGROW>
        else
            removedFix = removedFix + 1;     % valid part too short
        end
    end
    if all(~seg), removedFix = removedFix + 1; end  % fixation entirely in blink
end

clean.fixationtimes    = newTimes;
clean.fixations        = newMean;
clean.fixation_split   = logical(newSplit);
clean.removed_fixations = removedFix;
clean.blink_mask       = blink_mask;

fprintf(['cleanEventsByBlink: %d fixations kept (%d split by blinks), ' ...
         '%d saccades kept, removed %d saccades and %d fixation parts.\n'], ...
    size(clean.fixationtimes,2), sum(clean.fixation_split), ...
    size(clean.saccadetimes,2), clean.removed_saccades, clean.removed_fixations);

end
