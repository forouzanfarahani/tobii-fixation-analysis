function [hga, info] = computeHGA(sig, fs, varargin)
%COMPUTEHGA  Broadband high-gamma amplitude via sub-band filter-Hilbert.
%
%   [hga, info] = computeHGA(sig, fs, ...)
%
%   Sub-band FIR bandpass, Hilbert envelope, per-band normalization, average
%   across bands. Per-band normalization is what removes the 1/f weighting;
%   without it the lowest sub-band dominates the average.
%
%   Run on CONTINUOUS data (a whole movie window), one channel at a time.
%   Epoch afterwards. Filtering per epoch puts the filter transient inside
%   the analysis window, which is exactly where the event of interest sits.
%
%   Line noise should already be removed upstream (ieeg_common notches
%   60/120/180 Hz by default).
%
%   NAME-VALUE OPTIONS (defaults)
%     'freqs'      70:10:150   sub-band edges (Hz)
%     'filterDur'  0.15        FIR length in SECONDS, scaled by fs so the
%                              effective bandwidth is constant across
%                              recordings with different sample rates
%     'bandNorm'   'logz'      'logz' | 'zscore' | 'mean' | 'db'
%
%   OUTPUTS
%     hga  : 1 x time. Filter transients and non-finite input samples are
%            NaN. Downstream epoching must check for NaN.
%     info : struct with freqs, firOrder, edgeSamples, edgeSec, bandMean,
%            bandStd, pctBad. Check bandMean across bands: one band far
%            above its neighbours means residual line noise on that contact.
%
%   Reference: Nourski et al. 2018; Ray & Maunsell 2011 (broadband
%   rationale); Foster et al. 2015 Neuron (human MTL application).
%
%   See also EPOCHHGA, IEEG_COMMON, IEEG_REREF

p = inputParser;
p.addParameter('freqs',     70:10:150, @isvector);
p.addParameter('filterDur', 0.15,      @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('bandNorm',  'logz',    @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
freqs     = p.Results.freqs;
filterDur = p.Results.filterDur;
bandNorm  = lower(char(p.Results.bandNorm));

dat = sig(:);
n   = numel(dat);

% ---- validate --------------------------------------------------------
if freqs(end) >= fs/2
    error('computeHGA:nyquist', ...
        'Top band edge %.1f Hz is at or above Nyquist (%.1f Hz).', ...
        freqs(end), fs/2);
end

firOrder = round(filterDur * fs);
if mod(firOrder, 2) == 1, firOrder = firOrder + 1; end
if n < 3*firOrder
    error('computeHGA:tooShort', ...
        'Signal is %d samples; filtfilt needs > %d. Shorten filterDur.', ...
        n, 3*firOrder);
end

% ---- interpolate non-finite samples before filtering -----------------
% filtfilt propagates NaN across the whole trace. Zero-filling instead
% creates a step edge that rings through the filter. Interpolate, then
% NaN these samples again at the end and exclude them from the stats.
bad = ~isfinite(dat);
if all(bad)
    error('computeHGA:allBad', 'No finite samples in this channel.');
end
if any(bad)
    idx = (1:n)';
    dat(bad) = interp1(idx(~bad), dat(~bad), idx(bad), 'linear', 'extrap');
end
good = ~bad;

% ---- sub-band envelopes ---------------------------------------------
nb  = numel(freqs) - 1;
env = zeros(n, nb);
for fi = 1:nb
    b = fir1(firOrder, [freqs(fi)/(fs/2) freqs(fi+1)/(fs/2)]);
    env(:,fi) = abs(hilbert(filtfilt(b, 1, dat)));
end

% ---- per-band normalization, stats from good samples only ------------
switch bandNorm
    case 'logz'
        % Envelope amplitude is roughly log-normal, so log first. Without
        % it, occasional large transients inflate the SD and compress the
        % rest of the trace.
        L  = log(env + eps);
        mu = mean(L(good,:), 1);
        sd = std( L(good,:), 0, 1);
        nf = (L - mu) ./ sd;
    case 'zscore'
        mu = mean(env(good,:), 1);
        sd = std( env(good,:), 0, 1);
        nf = (env - mu) ./ sd;
    case 'mean'
        nf = env ./ mean(env(good,:), 1);
    case 'db'
        nf = 20*log10(env ./ mean(env(good,:), 1));   % 20* for amplitude
    otherwise
        error('computeHGA:bandNorm', ...
            'bandNorm must be logz, zscore, mean, or db.');
end

hga = mean(nf, 2)';

% ---- NaN the filter transients and the bad samples -------------------
edge = firOrder;                       % filtfilt doubles the effective order
hga(1:min(edge,n))       = NaN;
hga(max(1,n-edge+1):end) = NaN;
hga(bad')                = NaN;

info = struct( ...
    'freqs',       freqs, ...
    'firOrder',    firOrder, ...
    'filterDur',   filterDur, ...
    'edgeSamples', edge, ...
    'edgeSec',     edge/fs, ...
    'bandNorm',    bandNorm, ...
    'pctBad',      100*mean(bad), ...
    'bandMean',    mean(env(good,:), 1), ...
    'bandStd',     std( env(good,:), 0, 1));
end
