function T = compare_shift_itpc(matNoShift, matShift, postWin)
%COMPARE_SHIFT_ITPC  Numerically check whether the ClusterFix onset shift helped.
%
%   T = compare_shift_itpc(matNoShift, matShift)
%   T = compare_shift_itpc(matNoShift, matShift, [0.05 0.40])
%
%   Reads two *_unfold_compare.mat files (one produced with
%   saccadeOnsetShiftEyeSamples = 0, the other with = 3) and, for every
%   target contact and both reference methods, pulls the PEAK theta-band
%   ITPC inside a post-saccade time window. Prints a side-by-side table
%   and returns it.
%
%   The logic of the check: a CORRECT early-detection correction tightens
%   phase alignment across trials, so peak ITPC should go UP (or hold). If
%   peak ITPC drops with the shift, the shift is wrong-signed or too large.
%   Read the sign of the change, not just the magnitude.
%
%   matNoShift : full path to the shift=0 *_unfold_compare.mat
%   matShift   : full path to the shift=3 *_unfold_compare.mat
%   postWin    : [t0 t1] s, theta ITPC is maxed over this window and the
%                theta band. Default [0.05 0.40], the reset window.
%
%   Returns a table T with one row per contact x method.

if nargin < 3 || isempty(postWin), postWin = [0.05 0.40]; end

A = load(matNoShift);
B = load(matShift);

% sanity: same channels, same grids (they must be, same pipeline)
assert(isequal(A.tfrChannels, B.tfrChannels), 'tfrChannels differ between files');
chans   = A.tfrChannels;
methods = {'CMR','BIP'};

freqsA = A.Tfr.freqs(:)'; ttA = A.tt(:)';
freqsB = B.Tfr.freqs(:)'; ttB = B.tt(:)';
tb     = A.thetaBand;

% band + window masks (computed per file in case grids differ by a sample)
fmA = freqsA>=tb(1) & freqsA<=tb(2);   wmA = ttA>=postWin(1) & ttA<=postWin(2);
fmB = freqsB>=tb(1) & freqsB<=tb(2);   wmB = ttB>=postWin(1) & ttB<=postWin(2);

rowNames = {};
Ch = {}; Me = {}; noShift = []; withShift = []; delta = []; pct = []; verdict = {};

for t = 1:numel(chans)
    for m = 1:numel(methods)
        nm = methods{m};
        % peak theta ITPC in the post window, each file
        pA = A.Tfr.(nm).itpc{t}(fmA, wmA);  vA = max(pA(:));
        pB = B.Tfr.(nm).itpc{t}(fmB, wmB);  vB = max(pB(:));

        d  = vB - vA;
        pc = 100 * d / max(vA, eps);

        if     pc >=  3, vd = 'up (shift helps)';
        elseif pc <= -3, vd = 'DOWN (shift hurts)';
        else             vd = 'flat (within noise)';
        end

        Ch{end+1,1}       = chans{t};       %#ok<AGROW>
        Me{end+1,1}       = nm;             %#ok<AGROW>
        noShift(end+1,1)  = vA;             %#ok<AGROW>
        withShift(end+1,1)= vB;             %#ok<AGROW>
        delta(end+1,1)    = d;              %#ok<AGROW>
        pct(end+1,1)      = pc;             %#ok<AGROW>
        verdict{end+1,1}  = vd;             %#ok<AGROW>
        rowNames{end+1,1} = sprintf('%s_%s', chans{t}, nm); %#ok<AGROW>
    end
end

T = table(Ch, Me, noShift, withShift, delta, pct, verdict, ...
    'VariableNames', {'contact','method','itpc_noShift','itpc_shift', ...
                      'delta','pct_change','verdict'});

fprintf('\nPeak theta (%g-%g Hz) ITPC in post window [%.2f %.2f] s\n', ...
    tb(1), tb(2), postWin(1), postWin(2));
fprintf('shift file: %s\n', matShift);
fprintf('base  file: %s\n\n', matNoShift);
disp(T);

% headline read on the strongest contacts
strong = {'D3','D2','B3'};
fprintf('--- read on strong contacts ---\n');
for s = 1:numel(strong)
    idx = strcmp(T.contact, strong{s});
    if any(idx)
        sub = T(idx,:);
        [~,bi] = max(sub.itpc_shift);          % report the method that carries the effect
        fprintf('%-4s %s: %.3f -> %.3f (%+.1f%%) %s\n', ...
            strong{s}, sub.method{bi}, sub.itpc_noShift(bi), ...
            sub.itpc_shift(bi), sub.pct_change(bi), sub.verdict{bi});
    end
end
fprintf('\nIf the strong contacts are "up" or "flat", the +25 ms shift is safe to keep.\n');
fprintf('If any strong contact is "DOWN", set saccadeOnsetShiftEyeSamples = 0 and rerun.\n\n');
end
