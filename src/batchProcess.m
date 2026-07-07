function summary = batchProcess(gazeDir, logDir, outDir, varargin)
%BATCHPROCESS  Run the fixation/saccade pipeline over a folder of movies.
%
%   summary = batchProcess(gazeDir, logDir, outDir, ...)
%
%   For every '*_gazedata.mat' in gazeDir, finds the matching '<stem>_log.mat'
%   in logDir, runs processMovie, and saves '<stem>_fix.mat' (+ QC png) in
%   outDir. Movies whose result already exists are SKIPPED unless
%   'Overwrite', true is passed, so the batch can be re-run to resume.
%
%   INPUTS
%     gazeDir : folder with the raw '*_gazedata.mat' files
%               (e.g. 'D:\Data\eyetracking_data\gazePoint')
%     logDir  : folder with the '*_log.mat' files
%               (e.g. 'D:\Data\eyetracking_data\logFile')
%     outDir  : folder for results
%               (e.g. 'D:\Data\eyetracking_data\sac_fix')
%
%   COMMON OPTIONS (forwarded to processMovie)
%     'Overwrite'     false   reprocess movies that already have a result
%     'BlinkMarginMs' 25
%     'PreStim'       0.2
%     'MaxInterpMs'   100
%     'MakeQCPlot'    true
%
%   OUTPUT
%     summary : table, one row per movie (file, nFix, nSac, pctBlink,
%               removedSac, removedFix, status). status is 'ok', 'skipped',
%               or an error message. Written to <outDir>/batch_summary.csv.

ip = inputParser; ip.KeepUnmatched = true;
ip.addParameter('Overwrite', false);
ip.parse(varargin{:});
overwrite = ip.Results.Overwrite;
fwd = reshape([fieldnames(ip.Unmatched) struct2cell(ip.Unmatched)].', 1, []);

if exist(gazeDir,'dir') ~= 7, error('batchProcess:noGazeDir','Not a folder: %s', gazeDir); end
if exist(logDir,'dir')  ~= 7, error('batchProcess:noLogDir', 'Not a folder: %s', logDir);  end
if exist(outDir,'dir')  ~= 7, mkdir(outDir); end

files = dir(fullfile(gazeDir, '*_gazedata.mat'));
if isempty(files)
    error('batchProcess:noFiles', 'No *_gazedata.mat found in %s', gazeDir);
end
fprintf('batchProcess: %d movie file(s) in %s\n', numel(files), gazeDir);

n = numel(files);
[names, status] = deal(strings(n,1));
[nFix, nSac, pctBlk, remSac, remFix] = deal(nan(n,1));

for i = 1:n
    gazePath = fullfile(files(i).folder, files(i).name);
    stem = regexprep(files(i).name, '_gazedata\.mat$', '');
    names(i) = string(files(i).name);
    logPath    = fullfile(logDir, [stem '_log.mat']);
    resultPath = fullfile(outDir, [stem '_fix.mat']);

    fprintf('[%d/%d] %s ... ', i, n, stem);

    % Fast skip: result exists and not overwriting -> load only what we need
    if ~overwrite && exist(resultPath,'file') == 2
        try
            R = load(resultPath, 'clean', 'blink_mask');
            nFix(i)   = size(R.clean.fixationtimes,2);
            nSac(i)   = size(R.clean.saccadetimes,2);
            pctBlk(i) = 100*mean(R.blink_mask);
            remSac(i) = R.clean.removed_saccades;
            remFix(i) = R.clean.removed_fixations;
        catch
        end
        status(i) = "skipped";
        fprintf('skipped (done)\n');
        continue;
    end

    % Missing log -> record and move on
    if exist(logPath,'file') ~= 2
        status(i) = "ERROR: missing log " + string([stem '_log.mat']);
        fprintf('ERROR (no log)\n');
        continue;
    end

    try
        out = processMovie(gazePath, 'LogFile', logPath, 'OutDir', outDir, ...
                           'Overwrite', overwrite, fwd{:});
        nFix(i)   = size(out.clean.fixationtimes,2);
        nSac(i)   = size(out.clean.saccadetimes,2);
        pctBlk(i) = 100*mean(out.blink_mask);
        remSac(i) = out.clean.removed_saccades;
        remFix(i) = out.clean.removed_fixations;
        status(i) = string(out.status);
        fprintf('ok\n');
    catch ME
        status(i) = "ERROR: " + string(ME.message);
        fprintf('ERROR\n');
        warning('batchProcess:movieFailed', '%s -> %s', stem, ME.message);
    end
end

summary = table(names, nFix, nSac, pctBlk, remSac, remFix, status, ...
    'VariableNames', {'file','nFix','nSac','pctBlink','removedSac','removedFix','status'});

writetable(summary, fullfile(outDir, 'batch_summary.csv'));
fprintf('batchProcess: %d ok, %d skipped, %d errors. Summary -> %s\n', ...
    sum(status=="ok"), sum(status=="skipped"), sum(startsWith(status,"ERROR")), ...
    fullfile(outDir, 'batch_summary.csv'));

end
