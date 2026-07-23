function [keepFace, keepNon, info] = matchByDuration(durMs, isFace, isNon, varargin)
%MATCHBYDURATION  Subsample two conditions to matched fixation-duration bins.
%
%   [keepFace, keepNon, info] = matchByDuration(durMs, isFace, isNon, ...)
%
%   WITHIN ONE SUBJECT, given per-fixation duration and logical face / non-face
%   masks, returns logical masks selecting a duration-matched subset of each
%   condition: duration is split into quantile bins of the pooled (face+non)
%   distribution, and in each bin the same number of face and non-face
%   fixations is kept (min of the two, randomly sampled). This removes the
%   duration confound (faces are usually fixated longer, and it can even
%   reverse across subjects), so a downstream face-vs-non contrast is not a
%   duration contrast in disguise.
%
%   Call this PER SUBJECT, never on pooled-across-subject data — the confound's
%   sign varies by subject.
%
%   OPTIONS (defaults)
%     'NBins'  8      number of duration quantile bins
%     'Edges'  []     explicit bin edges (ms); overrides NBins
%     'Seed'   1      rng seed for the subsampling
%
%   OUTPUT
%     keepFace, keepNon : logical, same length as durMs
%     info : struct (edges, nFace, nNon, medFace, medNon)

ip = inputParser;
ip.addParameter('NBins', 8);
ip.addParameter('Edges', []);
ip.addParameter('Seed', 1);
ip.parse(varargin{:}); opt = ip.Results;

durMs = durMs(:); isFace = logical(isFace(:)); isNon = logical(isNon(:));
n = numel(durMs);
keepFace = false(n,1); keepNon = false(n,1);

d = durMs(isFace | isNon);
if isempty(opt.Edges), edges = quantileEdges(d, opt.NBins);
else,                  edges = opt.Edges(:)'; end

rng(opt.Seed);
for b = 1:numel(edges)-1
    if b < numel(edges)-1, inBin = durMs >= edges(b) & durMs <  edges(b+1);
    else,                  inBin = durMs >= edges(b) & durMs <= edges(b+1); end   % last bin inclusive
    fIdx = find(inBin & isFace);
    nIdx = find(inBin & isNon);
    k = min(numel(fIdx), numel(nIdx));
    if k == 0, continue; end
    keepFace(fIdx(randperm(numel(fIdx), k))) = true;
    keepNon( nIdx(randperm(numel(nIdx), k))) = true;
end

info = struct('edges', edges, 'nFace', sum(keepFace), 'nNon', sum(keepNon), ...
    'medFace', median(durMs(keepFace)), 'medNon', median(durMs(keepNon)));
end

% -------------------------------------------------------------------------
function edges = quantileEdges(x, nb)
x = sort(x(:)); n = numel(x);
if n < 2, edges = [min(x)-1 max(x)+1]; return; end
p = linspace(0, 1, nb+1);
edges = interp1((0.5:n-0.5)/n, x, p, 'linear', 'extrap');
edges = unique(edges);
edges(1) = edges(1) - 1; edges(end) = edges(end) + 1;   % make endpoints inclusive
end
