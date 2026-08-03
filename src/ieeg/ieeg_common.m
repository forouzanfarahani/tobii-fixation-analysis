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
%     'TargetFs'    []           downsample to this rate after notching
%                                ([] = leave at the EDF's native rate).
%                                Must divide the native rate by an integer.
%     'ApplyNotch'  true         notch at NotchFreqs before returning
%     'NotchFreqs'  [60 120 180] Hz
%     'NotchQ'      35           notch quality factor
%     'Exclude'     {'DC','EKG','ECG','EMG','EYE','TRIG','OSAT','PR','Pleth',
%                    'C255','C256'}   label substrings to drop (case-insensitive)
%
%   OUTPUT struct D
%     .data      channels x time (iEEG only)
%     .labels    cellstr channel labels
%     .fs        sample rate (Hz) of the returned data (= TargetFs if set)
%     .fsNative  sample rate of the EDF as recorded, before any downsampling
%     .t         absolute EDF time vector (s) for the window
%     .badFinite logical, true for channels with NaN/Inf samples
%     .winSec    [start end] actually used (after padding/clamping)
%
%   ORDER OF OPERATIONS. Windowing and notching happen at the NATIVE rate,
%   where 60/120/180 Hz are comfortably resolved, and the downsample comes
%   last. Windowing is done in seconds, so it is unaffected either way, and
%   every caller that derives sample indices from D.fs stays consistent
%   automatically.

ip = inputParser;
ip.addParameter('PadSec', 0);
ip.addParameter('TargetFs', []);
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

% ---- Downsample (after notching, at the very end) -------------------------
fsNative = fs;
if ~isempty(opt.TargetFs) && opt.TargetFs > 0 && abs(opt.TargetFs - fs) > 1e-9
    r = fs / opt.TargetFs;
    assert(r >= 1 && abs(r - round(r)) < 1e-9, 'ieeg_common:badTargetFs', ...
        'TargetFs (%g Hz) must divide the EDF rate (%g Hz) by an integer.', ...
        opt.TargetFs, fs);
    r = round(r);
    fprintf('Downsampling %g -> %g Hz (factor %d)...\n', fs, opt.TargetFs, r);

    % resample() applies a linear-phase FIR anti-alias filter and
    % compensates its own group delay, so event latencies are NOT shifted.
    % It cannot cross NaN, so channels already flagged badFinite are plain-
    % subsampled instead: they are skipped downstream and only need to keep
    % the same length and stay non-finite.
    %
    % ANTI-ALIAS ORDER. The resample defaults (N=10, beta=5) give an 81-tap
    % filter with roughly -50 dB of stopband. Decimating 2048 -> 512 folds
    % everything above 256 Hz back down, and the 60 Hz harmonics that land
    % inside a 70-150 Hz HGA band are 420, 600, 660 and 900 Hz -- none of
    % which the 60/120/180 notch above touches. N=20, beta=8 costs one
    % longer FIR pass and buys about -80 dB there. The passband edge stays
    % at the new Nyquist (256 Hz), so 150 Hz is still flat.
    good = find(~badFinite);
    if ~isempty(good)
        R    = resample(double(data(good,:)).', 1, r, 20, 8).';   % ch x newT
        nNew = size(R, 2);
    else
        R    = [];
        nNew = numel(1:r:size(data,2));
    end
    dsData = nan(size(data,1), nNew);
    if ~isempty(good), dsData(good,:) = R; end
    for k = reshape(find(badFinite), 1, [])
        v = data(k, 1:r:end);
        m = min(nNew, numel(v));
        dsData(k, 1:m) = v(1:m);
    end

    data = dsData;
    fs   = opt.TargetFs;
    tWin = tWin(1) + (0:nNew-1)/fs;
    fprintf('  %d samples at %g Hz\n', nNew, fs);
end

D = struct('data', data, 'labels', {cellstr(labels)}, 'fs', fs, ...
           'fsNative', fsNative, ...
           't', tWin, 'badFinite', badFinite, 'winSec', [wStart wEnd]);
end
