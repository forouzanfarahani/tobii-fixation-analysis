function T = extract_peak_itpc(matDir, gates, targets, methods, thetaBand, postWin)
%EXTRACT_PEAK_ITPC  Tabulate peak theta ITPC across ISI-gate runs.
%
%   T = extract_peak_itpc(matDir, gates, targets, methods, thetaBand, postWin)
%
%   For each ISI-gate .mat, each target contact, and each method (CMR/BIP),
%   finds the maximum ITPC inside the theta band and the post-saccade window,
%   and reports the value plus the frequency and time where it occurs. This is
%   the invariance check: peak FREQ and TIME should be flat across gates for a
%   real rhythm; peak VALUE may rise or hold as N drops.
%
%   Reads the Tfr struct saved by compare_reref_theta_pooled.m:
%     Tfr.freqs (1 x nF), Tfr.t (1 x nTime), Tfr.channels (cellstr),
%     Tfr.CMR.itpc{t} and Tfr.BIP.itpc{t}  (nF x nTime each).
%   NOTE: that saved map is the tfrNumCycles run (5 cyc), not the 7-cyc
%   per-shank figure. Consistent across gates, which is what we need.
%
%   DEFAULTS (call with no args to use them)
%     matDir    'D:\Data\eyetracking_data\pooled_compare'
%     gates     {'200ms','250ms','300ms'}   -> file stem ..._pooled_compare_<gate>.mat
%     targets   {'B3','D2','D3','E''2'}
%     methods   {'CMR','BIP'}
%     thetaBand [4 8]
%     postWin   [0.05 0.40]   s, post-saccade search window (avoids t=0 spike
%                             and the low-freq wavelet edge glow near +0.5 s)

if nargin < 1 || isempty(matDir),   matDir   = 'D:\Data\eyetracking_data\pooled_compare'; end
if nargin < 2 || isempty(gates),    gates    = {'200ms','250ms','300ms'}; end
if nargin < 3 || isempty(targets),  targets  = {'B3','D2','D3','E''2'}; end
if nargin < 4 || isempty(methods),  methods  = {'CMR','BIP'}; end
if nargin < 5 || isempty(thetaBand),thetaBand = [4 8]; end
if nargin < 6 || isempty(postWin),  postWin  = [0.05 0.40]; end

fileStem = 'NY961_b2_pooled_pooled_compare_%s.mat';   % <- adjust if your stem differs

rows = {};   % accumulate table rows
for g = 1:numel(gates)
    fpath = fullfile(matDir, sprintf(fileStem, gates{g}));
    if exist(fpath,'file') ~= 2
        warning('extract_peak_itpc:noFile', 'missing: %s', fpath); continue;
    end
    S = load(fpath, 'Tfr', 'nSacTotal');
    if ~isfield(S,'Tfr')
        warning('extract_peak_itpc:noTfr', 'no Tfr struct in %s (was plotTFR on?)', fpath); continue;
    end
    Tfr = S.Tfr;
    N   = ''; if isfield(S,'nSacTotal'), N = S.nSacTotal; end

    f = Tfr.freqs(:); t = Tfr.t(:);
    fMask = f >= thetaBand(1) & f <= thetaBand(2);
    tMask = t >= postWin(1)   & t <= postWin(2);
    fIdx  = find(fMask); tIdx = find(tMask);

    for c = 1:numel(targets)
        ci = find(strcmp(Tfr.channels, targets{c}), 1);
        if isempty(ci)
            warning('target %s not in Tfr.channels for gate %s', targets{c}, gates{g});
            continue;
        end
        for m = 1:numel(methods)
            nm = methods{m};
            if ~isfield(Tfr, nm) || numel(Tfr.(nm).itpc) < ci || isempty(Tfr.(nm).itpc{ci})
                continue;
            end
            M = Tfr.(nm).itpc{ci};                 % nF x nTime
            sub = M(fIdx, tIdx);                   % theta x postwin
            [pk, lin] = max(sub(:));
            [rr, cc]  = ind2sub(size(sub), lin);
            pkFreq = f(fIdx(rr));
            pkTime = t(tIdx(cc));
            rows(end+1,:) = {targets{c}, nm, gates{g}, N, pk, pkFreq, pkTime}; %#ok<AGROW>
        end
    end
end

T = cell2table(rows, 'VariableNames', ...
    {'contact','method','gate','N','peakITPC','peakFreqHz','peakTimeS'});

% sort so each contact/method block shows the three gates together
T = sortrows(T, {'contact','method','gate'});

% pretty print
fprintf('\nPeak theta ITPC (%.0f-%.0f Hz, %.0f-%.0f ms post-saccade)\n', ...
    thetaBand(1), thetaBand(2), postWin(1)*1000, postWin(2)*1000);
disp(T);

% compact invariance view: peak freq and time across gates, per contact/method
fprintf('Invariance (peak freq Hz / peak time ms) by gate:\n');
uc = unique(T.contact, 'stable');
for i = 1:numel(uc)
    for m = 1:numel(methods)
        sel = strcmp(T.contact, uc{i}) & strcmp(T.method, methods{m});
        if ~any(sel), continue; end
        sub = T(sel,:);
        parts = arrayfun(@(k) sprintf('%s: %.1fHz/%.0fms(itpc %.3f)', ...
            sub.gate{k}, sub.peakFreqHz(k), sub.peakTimeS(k)*1000, sub.peakITPC(k)), ...
            1:height(sub), 'uni', 0);
        fprintf('  %-4s %-3s  %s\n', uc{i}, methods{m}, strjoin(parts, ' | '));
    end
end
end
