function D = ieeg_common(edfPath, winStartSec, winEndSec, varargin)
%IEEG_COMMON  Load an EDF, window it, drop non-iEEG channels, notch-filter.
%
%   D = ieeg_common(edfPath, winStartSec, winEndSec, ...)
%
%   Shared front-end for the movie iEEG inspection scripts. Loads the EDF
%   (BioSig sload), windows to [winStartSec, winEndSec] (+ optional pad),
%   removes non-iEEG channels, and applies a notch filter. Channels with any
%   NaN/Inf samples (sload marks dropouts as NaN) are left unfiltered and
%   flagged so downstream code can skip them.
%
%   NAME-VALUE OPTIONS (defaults)
%     'PadSec'      0            seconds added before/after the window
%     'ApplyNotch'  true         notch at NotchFreqs before returning
%     'NotchFreqs'  [60 120 180] Hz
%     'NotchQ'      35           notch quality factor
%     'Exclude'     {'DC','EKG','ECG','EMG','EYE','TRIG','OSAT','PR','Pleth',
%                    'C255','C256'}   label substrings to drop (case-insensitive)
%
%   OUTPUT struct D
%     .data      channels x time (iEEG only)
%     .labels    cellstr channel labels
%     .fs        sample rate (Hz)
%     .t         absolute EDF time vector (s) for the window
%     .badFinite logical, true for channels with NaN/Inf samples
%     .winSec    [start end] actually used (after padding/clamping)

ip = inputParser;
ip.addParameter('PadSec', 0);
ip.addParameter('ApplyNotch', true);
ip.addParameter('NotchFreqs', [60 120 180]);
ip.addParameter('NotchQ', 35);
ip.addParameter('Exclude', {'DC','EKG','ECG','EMG','EYE','TRIG','OSAT', ...
                            'PR','Pleth','C255','C256'});
ip.parse(varargin{:});
opt = ip.Results;

fprintf('Loading: %s\n', edfPath);
tic; [signal, hdr] = sload(edfPath); fprintf('  loaded in %.1f s\n', toc);
fs       = hdr.SampleRate;
chLabels = strtrim(hdr.Label);
nSampTot = size(signal, 1);

% ---- Window (seconds -> samples), robust to fs ---------------------------
wStart = max(0,            winStartSec - opt.PadSec);
wEnd   = min(nSampTot/fs,  winEndSec   + opt.PadSec);
sampStart = max(1,        round(wStart*fs) + 1);
sampEnd   = min(nSampTot, round(wEnd  *fs));
sigWin = signal(sampStart:sampEnd, :);
tWin   = (sampStart-1:sampEnd-1) / fs;
fprintf('Window: [%.1f, %.1f] s (%.1f min, %d samples)\n', ...
    wStart, wEnd, (wEnd-wStart)/60, sampEnd-sampStart+1);

% ---- Select iEEG channels ------------------------------------------------
keep = true(numel(chLabels), 1);
for k = 1:numel(opt.Exclude)
    keep = keep & ~contains(chLabels, opt.Exclude{k}, 'IgnoreCase', true);
end
idx    = find(keep);
labels = chLabels(idx);
data   = sigWin(:, idx)';                 % channels x time
fprintf('Keeping %d iEEG channels (excluded %d)\n', numel(idx), numel(chLabels)-numel(idx));

% ---- Notch filter (skip NaN/Inf channels) --------------------------------
badFinite = any(~isfinite(data), 2);
if opt.ApplyNotch
    fprintf('Notch filtering at %s Hz...\n', mat2str(opt.NotchFreqs));
    if any(badFinite)
        fprintf('  %d channel(s) have NaN/Inf and are left unfiltered.\n', sum(badFinite));
    end
    good = find(~badFinite);
    for f0 = opt.NotchFreqs
        wo = f0/(fs/2); bw = wo/opt.NotchQ;
        [b, a] = iirnotch(wo, bw);
        data(good, :) = filtfilt(b, a, data(good, :)')';
    end
end

D = struct('data', data, 'labels', {cellstr(labels)}, 'fs', fs, ...
           't', tWin, 'badFinite', badFinite, 'winSec', [wStart wEnd]);
end
