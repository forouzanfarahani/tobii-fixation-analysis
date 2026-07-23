function mi = pacTortMI(phase, amp, nbins)
%PACTORTMI  Tort et al. (2010) modulation index for phase-amplitude coupling.
%
%   mi = pacTortMI(phase, amp, nbins)
%
%   phase : low-frequency phase (radians, -pi..pi), 1 x N or N x 1
%   amp   : high-frequency amplitude (>= 0), same length as phase
%   nbins : number of phase bins (default 18)
%
%   Bins amplitude by phase, normalizes the mean-amplitude-per-bin to a
%   distribution, and returns the Kullback-Leibler distance from uniform,
%   normalized to [0,1] (0 = no coupling, larger = stronger). NaN samples in
%   either input are dropped. Returns NaN if too few valid samples.
%
%   This works on POOLED samples across many short epochs (it only needs many
%   (phase, amplitude) pairs, not one long continuous segment), which is why it
%   suits fixation-locked free-viewing data.

if nargin < 3 || isempty(nbins), nbins = 18; end
phase = phase(:); amp = amp(:);
ok = isfinite(phase) & isfinite(amp);
phase = phase(ok); amp = amp(ok);
if numel(phase) < nbins*20, mi = NaN; return; end     % need enough samples/bin

bin = floor((phase + pi) / (2*pi) * nbins) + 1;   % -pi..pi -> 1..nbins
bin(bin < 1) = 1; bin(bin > nbins) = nbins;
mA = accumarray(bin, amp, [nbins 1], @mean, 0);
if any(mA < 0), mA = mA - min(mA); end     % guard (amp should be >=0 already)
s = sum(mA);
if s <= 0, mi = NaN; return; end
P = mA / s; P(P <= 0) = eps;
H  = -sum(P .* log(P));
mi = (log(nbins) - H) / log(nbins);
end
