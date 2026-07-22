function R = detectIEDs(taskDir, varargin)
%DETECTIEDS  Run the two IED detectors on an iEEG EDF and save their output.
%
%   R = detectIEDs(taskDir, ...)
%
%   Output goes to <taskDir>/IEDs/detector_1 and .../detector_2 by default
%   (override with 'OutRoot'). The full-rate EDF is used; downsampled
%   *_512.EDF copies are skipped unless 'SkipDownsampled' is false.
%
%   Loads the EDF in taskDir through ieeg_common (drops non-iEEG channels,
%   notch-filters), optionally re-references, cleans NaN dropouts, then runs:
%
%     Detector 1  findIEDs / findRipples_a  -- one channel at a time, on a
%                 column vector of voltage; needs buzcode (bz_Filter) on the
%                 path plus the bz_BasenameFromBasepath shim.
%     Detector 2  spike_detector_hilbert_v23 (Janca 2015) -- all channels at
%                 once as a time x channel matrix, followed by NP_sortJanca.
%
%   All detection times are converted to ABSOLUTE EDF seconds (window start is
%   added), so they line up with loadMovieWindow / tobiiToEDF.
%
%   Saved under <OutRoot>/detector_1 and <OutRoot>/detector_2
%   (OutRoot defaults to <taskDir>/IEDs):
%     <sub>_block<b>_detector1.mat   allIEDs (per channel), T1 table, meta
%     <sub>_block<b>_detector1_IEDs.csv
%     <sub>_block<b>_detector2.mat   out, discharges, T2 table, sc/mc (sparse), meta
%     <sub>_block<b>_detector2_spikes.csv
%
%   NAME-VALUE OPTIONS (defaults)
%     'SubID'         ''        subject id for filenames (auto from EDF name)
%     'Block'         1
%     'Referencing'   'monopolar'   'monopolar' | 'median' | 'bipolar' | 'laplacian'
%     'Detectors'     [1 2]     which detectors to run
%     'Window'        []        [] = whole recording; else [startSec endSec]
%     'ApplyNotch'    true      notch 60/120/180 in ieeg_common
%     'Det1Thresholds'[3 10]    findIEDs low/high threshold (SD units)
%     'Det1Passband'  [10 60]   findIEDs band (Hz)
%     'Det2Settings'  '-k1 3.65 -h 60 -b 15'   Janca settings (-h 60 = US mains)
%     'RunSort'       true      build NP_sortJanca sc/mc rasters
%     'MaxRasterElems' 1e8      skip the raster if time*channels exceeds this
%     'DetectorRoot'  'D:\Codes\IED_Detectors'
%     'BuzcodeRoot'   'D:\Codes\ECoG analysis\buzcode-master'
%     'EDFName'       ''        explicit EDF filename (else auto-find)
%     'OutRoot'       ''        output base (default <taskDir>/IEDs)
%     'SkipDownsampled' true    ignore *_512.EDF; use the full-rate EDF
%
%   Requires ieeg_common / ieeg_reref on the path (repo src/ieeg).
%
%   See also IEEG_COMMON, SELECTCONTACTSBYANATOMY

ip = inputParser;
ip.addParameter('SubID', '');
ip.addParameter('Block', 1);
ip.addParameter('Referencing', 'monopolar');
ip.addParameter('Detectors', [1 2]);
ip.addParameter('Window', []);
ip.addParameter('ApplyNotch', true);
ip.addParameter('Det1Thresholds', [3 10]);
ip.addParameter('Det1Passband', [10 60]);
ip.addParameter('Det2Settings', '-k1 3.65 -h 60 -b 15');
ip.addParameter('RunSort', true);
ip.addParameter('MaxRasterElems', 1e8);
ip.addParameter('DetectorRoot', 'D:\Codes\IED_Detectors');
ip.addParameter('BuzcodeRoot', 'D:\Codes\ECoG analysis\buzcode-master');
ip.addParameter('EDFName', '');
ip.addParameter('OutRoot', '');
ip.addParameter('SkipDownsampled', true);
ip.parse(varargin{:});
opt = ip.Results;

outRoot = opt.OutRoot;
if isempty(outRoot), outRoot = fullfile(taskDir, 'IEDs'); end

% ---- paths ---------------------------------------------------------------
if ~isempty(opt.BuzcodeRoot) && exist(opt.BuzcodeRoot,'dir') == 7
    addpath(genpath(opt.BuzcodeRoot));
end
if exist(opt.DetectorRoot,'dir') == 7
    addpath(opt.DetectorRoot);
    addpath(fullfile(opt.DetectorRoot,'detector_1'));
    addpath(fullfile(opt.DetectorRoot,'detector_2'));
end
assert(~isempty(which('ieeg_common')), 'ieeg_common must be on the path (addpath the repo src/ieeg).');

% ---- locate EDF ----------------------------------------------------------
if ~isempty(opt.EDFName)
    edfPath = fullfile(taskDir, opt.EDFName);
    assert(exist(edfPath,'file')==2, 'EDF not found: %s', edfPath);
    [~, edfName, edfExt] = fileparts(edfPath); edfName = [edfName edfExt];
else
    hits = dir(fullfile(taskDir, '**', '*.EDF'));
    assert(~isempty(hits), 'No .EDF found under %s', taskDir);
    hits = hits([hits.bytes] > 0);                    % skip 0-byte placeholders
    assert(~isempty(hits), 'Only empty (0-byte) EDFs found under %s', taskDir);
    if opt.SkipDownsampled
        isDs = ~cellfun(@isempty, regexpi({hits.name}, '_512\.edf$', 'once'));
        if all(isDs)
            error('detectIEDs:onlyDownsampled', ...
                ['Only downsampled *_512.EDF files have data under %s; the ' ...
                 'full-rate EDF is missing or empty. Pass ''SkipDownsampled'',false ' ...
                 'to use the 512 Hz file, or set ''EDFName''.'], taskDir);
        end
        hits = hits(~isDs);                           % drop the _512 downsampled copies
    end
    [~, ord] = sort([hits.bytes], 'descend'); hits = hits(ord);   % prefer the largest full-rate
    if numel(hits) > 1
        warning('detectIEDs:multiEDF', 'Multiple EDFs; using largest: %s (%.0f MB)', ...
            hits(1).name, hits(1).bytes/1e6);
    end
    edfPath = fullfile(hits(1).folder, hits(1).name);
    edfName = hits(1).name;
end

subID = opt.SubID;
if isempty(subID)
    tok = regexp(edfName, '^(NY\d+)', 'tokens', 'once');
    if ~isempty(tok), subID = tok{1}; else, [~, subID] = fileparts(edfName); end
end

% ---- load + reference ----------------------------------------------------
if isempty(opt.Window)
    winStart = 0; winEnd = Inf;              % whole file (ieeg_common clamps)
else
    winStart = opt.Window(1); winEnd = opt.Window(2);
end
D = ieeg_common(edfPath, winStart, winEnd, 'PadSec', 0, 'ApplyNotch', opt.ApplyNotch);
fs = D.fs;
[data, labels] = ieeg_reref(D.data, D.labels, opt.Referencing);
labels = labels(:);                          % column cellstr (NP_sortJanca needs it)
tOffset = D.t(1);                            % absolute EDF seconds of sample 1

% ---- clean NaN dropouts --------------------------------------------------
% interpolate short gaps; drop channels that are entirely non-finite.
data = double(data);
nCh0 = size(data,1);
dropped = false(nCh0,1);
for c = 1:nCh0
    xr  = data(c,:);
    bad = ~isfinite(xr);
    if all(bad)
        dropped(c) = true;
    elseif any(bad)
        gi = find(~bad);
        xr(bad) = interp1(gi, xr(gi), find(bad), 'linear', 'extrap');
        data(c,:) = xr;
    end
end
if any(dropped)
    fprintf('Dropped %d all-NaN channel(s): %s\n', sum(dropped), strjoin(labels(dropped)', ' '));
end
droppedLabels = labels(dropped);
data   = data(~dropped, :);
labels = labels(~dropped);
nCh    = size(data,1);
assert(nCh > 0, 'No finite channels to detect on.');
fprintf('%s block %d: %d channels, fs=%g Hz, %.1f s (%s)\n', ...
    subID, opt.Block, nCh, fs, size(data,2)/fs, opt.Referencing);

stem = sprintf('%s_block%d', subID, opt.Block);
R = struct();

% ======================= Detector 1 ======================================
if ismember(1, opt.Detectors)
    assert(~isempty(which('bz_Filter')), ...
        'Detector 1 needs buzcode (bz_Filter) on the path -- set BuzcodeRoot.');
    assert(~isempty(which('bz_BasenameFromBasepath')), ...
        ['Detector 1 needs the bz_BasenameFromBasepath shim on the path ' ...
         '(ships in IED_Detectors root).']);
    d1dir = fullfile(outRoot, 'detector_1');
    if exist(d1dir,'dir') ~= 7, mkdir(d1dir); end
    fprintf('\n=== Detector 1 (findIEDs) over %d channels ===\n', nCh);

    th = opt.Det1Thresholds; pb = opt.Det1Passband;
    allIEDs = struct('channel',{},'label',{},'peaks',{},'timestamps',{},'peakNormedPower',{});
    rows = cell(0,8);
    for c = 1:nCh
        xcol = data(c,:).';
        ts   = (0:1/fs:numel(xcol)/fs - 1/fs).';
        try
            IEDs = runQuiet(@() findIEDs(xcol, ts, fs, th, pb, [], []));  % swallow chatty prints
        catch e
            warning('detectIEDs:det1chan', 'ch %d (%s): %s', c, labels{c}, e.message);
            continue;
        end
        pk = IEDs.peaks(:) + tOffset;
        ss = IEDs.timestamps + tOffset;        % Nx2 start/stop
        pw = IEDs.peakNormedPower(:);
        nEv = min([numel(pk), size(ss,1), numel(pw)]);
        allIEDs(end+1) = struct('channel',c,'label',labels{c}, ...
            'peaks',pk(1:nEv),'timestamps',ss(1:nEv,:),'peakNormedPower',pw(1:nEv)); %#ok<AGROW>
        for k = 1:nEv
            rows(end+1,:) = {subID, opt.Block, c, labels{c}, pk(k), ss(k,1), ss(k,2), pw(k)}; %#ok<AGROW>
        end
    end
    T1 = cell2table(rows, 'VariableNames', ...
        {'subject','block','channel','label','peak_sec','start_sec','stop_sec','peakNormedPower'});
    meta = struct('subID',subID,'block',opt.Block,'fs',fs,'referencing',opt.Referencing, ...
        'thresholds',th,'passband',pb,'tOffset',tOffset,'edfPath',edfPath, ...
        'labels',{labels},'droppedChannels',{droppedLabels},'detector','findIEDs/findRipples_a');
    save(fullfile(d1dir,[stem '_detector1.mat']), 'allIEDs','T1','meta','-v7.3');
    writetable(T1, fullfile(d1dir,[stem '_detector1_IEDs.csv']));
    fprintf('Detector 1: %d IEDs on %d channels -> %s\n', height(T1), numel(allIEDs), d1dir);
    R.det1 = struct('nEvents',height(T1),'dir',d1dir);
end

% ======================= Detector 2 ======================================
if ismember(2, opt.Detectors)
    d2dir = fullfile(outRoot, 'detector_2');
    if exist(d2dir,'dir') ~= 7, mkdir(d2dir); end
    fprintf('\n=== Detector 2 (Janca spike_detector_hilbert_v23) over %d channels ===\n', nCh);

    d = data.';                                % time x channels
    [out, discharges] = spike_detector_hilbert_v23(d, fs, opt.Det2Settings);

    pos  = out.pos(:) + tOffset;
    chan = out.chan(:);
    lab  = labels(min(max(chan,1), nCh));
    if isfield(out,'weight')
        w = out.weight(:);
    elseif isfield(out,'weigth')                 % their header spelling
        w = out.weigth(:);
    else
        w = nan(numel(pos),1);
    end
    T2 = table(repmat({subID},numel(pos),1), repmat(opt.Block,numel(pos),1), ...
        pos, chan, lab, out.con(:), w, ...
        'VariableNames', {'subject','block','pos_sec','channel','label','type_con','weight'});

    sc = []; mc = [];                          % NP_sortJanca rasters (sparse)
    if opt.RunSort
        if numel(d) <= opt.MaxRasterElems
            [scF, mcF] = NP_sortJanca(size(d), out, discharges, fs, labels, 1);
            sc = sparse(scF); mc = sparse(mcF);
        else
            warning('detectIEDs:rasterSkip', ...
                ['Skipping NP_sortJanca raster: %d elements (time*chan) exceeds ' ...
                 'MaxRasterElems=%g. The spike table is still saved; raster a ' ...
                 'channel subset if you need sc/mc.'], numel(d), opt.MaxRasterElems);
        end
    end
    meta = struct('subID',subID,'block',opt.Block,'fs',fs,'referencing',opt.Referencing, ...
        'settings',opt.Det2Settings,'tOffset',tOffset,'edfPath',edfPath, ...
        'labels',{labels},'droppedChannels',{droppedLabels},'detector','spike_detector_hilbert_v23');
    save(fullfile(d2dir,[stem '_detector2.mat']), 'out','discharges','T2','sc','mc','meta','-v7.3');
    writetable(T2, fullfile(d2dir,[stem '_detector2_spikes.csv']));
    fprintf('Detector 2: %d spikes -> %s\n', height(T2), d2dir);
    R.det2 = struct('nSpikes',height(T2),'dir',d2dir);
end

fprintf('\nDone. Output under %s\n', outRoot);
end

% -------------------------------------------------------------------------
function y = runQuiet(fn)
% Run fn() while swallowing its console output (findRipples_a prints a few
% lines per channel). Errors still propagate to the caller's try/catch.
assert(isa(fn,'function_handle'));
y = [];
txt = evalc('y = fn();'); %#ok<NASGU>
end
