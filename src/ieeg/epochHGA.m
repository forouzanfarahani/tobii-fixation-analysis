function [epA, epB, bInfo] = epochHGA(hga, idxA, idxB, win, baseMask, mode)
%EPOCHHGA  Epoch continuous HGA for two conditions with a POOLED baseline.
%
%   [epA, epB, bInfo] = epochHGA(hga, idxA, idxB, win, baseMask, mode)
%
%   INPUTS
%     hga      : 1 x time, continuous HGA from computeHGA (may contain NaN)
%     idxA     : sample indices of condition A events (e.g. on-face fixations)
%     idxB     : sample indices of condition B events (e.g. non-face)
%     win      : sample offsets around each event, e.g. round(-0.3*fs):round(0.6*fs)
%     baseMask : logical over win, true for baseline samples
%     mode     : 'pooled' (default) | 'pertrial'
%
%   Why pooled: normalizing each condition against its own baseline removes
%   any real baseline difference between conditions, which is part of the
%   effect. Normalizing per trial against a short baseline is unstable when
%   the baseline is comparable in length to the envelope smoothing (see
%   computeHGA info.edgeSec). Pooling across BOTH conditions gives one
%   reference and keeps the contrast unbiased.
%
%   'pertrial' is kept for backward comparison only. It is defensible if
%   baseWin is several times the envelope smoothing timescale.
%
%   Epochs containing NaN (filter edge or bad sample) or running off the
%   end of the array are dropped. bInfo reports how many, per condition.
%
%   OUTPUTS
%     epA, epB : trials x time, baseline-normalized
%     bInfo    : struct with nA, nB, nDroppedA, nDroppedB, mode, and (for
%                'pooled') the mu/sd actually used
%
%   See also COMPUTEHGA

if nargin < 6 || isempty(mode), mode = 'pooled'; end

[rawA, okA] = cutEpochs(hga, idxA, win);
[rawB, okB] = cutEpochs(hga, idxB, win);

bInfo = struct('nA', size(rawA,1), 'nB', size(rawB,1), ...
               'nDroppedA', sum(~okA), 'nDroppedB', sum(~okB), ...
               'mode', lower(mode), 'mu', NaN, 'sd', NaN);
% Kept-trial masks (logical over idxA/idxB). Callers need these to keep any
% per-trial metadata (e.g. CV block labels) aligned with the returned epochs,
% because trials with NaN samples are dropped and the survivors compacted.
bInfo.okA = okA;
bInfo.okB = okB;

if isempty(rawA) || isempty(rawB)
    epA = rawA; epB = rawB; return;
end

switch lower(mode)
    case 'pooled'
        bAll = [rawA(:, baseMask); rawB(:, baseMask)];
        mu = mean(bAll(:));
        sd = std(bAll(:));
        if sd == 0 || ~isfinite(sd)
            error('epochHGA:badBaseline', ...
                'Pooled baseline SD is zero or non-finite.');
        end
        epA = (rawA - mu) / sd;
        epB = (rawB - mu) / sd;
        bInfo.mu = mu;
        bInfo.sd = sd;

    case 'pertrial'
        epA = perTrial(rawA, baseMask);
        epB = perTrial(rawB, baseMask);

    otherwise
        error('epochHGA:mode', 'mode must be pooled or pertrial.');
end
end

% -------------------------------------------------------------------------
function [ep, ok] = cutEpochs(hga, idx, win)
n  = numel(idx);
nT = numel(win);
ep = nan(n, nT);
ok = false(n,1);
L  = numel(hga);
for it = 1:n
    s = idx(it) + win;
    if s(1) < 1 || s(end) > L, continue; end
    e = hga(s);
    if any(~isfinite(e)), continue; end     % filter edge or bad sample
    ep(it,:) = e;
    ok(it)   = true;
end
ep = ep(ok,:);
end

% -------------------------------------------------------------------------
function ep = perTrial(raw, baseMask)
ep = nan(size(raw));
for it = 1:size(raw,1)
    b = raw(it, baseMask);
    s = std(b);
    if s == 0 || ~isfinite(s), continue; end
    ep(it,:) = (raw(it,:) - mean(b)) / s;
end
ep = ep(all(isfinite(ep),2), :);
end
