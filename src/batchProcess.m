function summary = batchProcess(dataDir, varargin)
%BATCHPROCESS  Run the fixation/saccade pipeline over every movie in a folder.
%
%   summary = batchProcess(dataDir, ...)
%
%   Finds all '*_gazedata.mat' files under dataDir (recursively), runs
%   processMovie on each, and returns/saves a summary table. Any name-value
%   option is forwarded to processMovie (and onward to preprocessForClusterFix).
%
%   INPUT
%     dataDir : folder containing (or nesting) the '*_gazedata.mat' files.
%
%   COMMON OPTIONS (forwarded)
%     'OutDir'        'results'
%     'BlinkMarginMs' 25
%     'PreStim'       0.2
%     'MaxInterpMs'   100
%     'MakeQCPlot'    true
%
%   OUTPUT
%     summary : table with one row per movie (file, nFix, nSac, pctBlink,
%               removedSac, removedFix, status). Also written to
%               <OutDir>/batch_summary.csv.

ip = inputParser; ip.KeepUnmatched = true;
ip.addParameter('OutDir', 'results');
ip.parse(varargin{:});
outDir = ip.Results.OutDir;
fwd = reshape([fieldnames(ip.Unmatched) struct2cell(ip.Unmatched)].', 1, []);
fwd = [fwd, {'OutDir', outDir}];

files = dir(fullfile(dataDir, '**', '*_gazedata.mat'));
if isempty(files)
    error('batchProcess:noFiles', 'No *_gazedata.mat found under %s', dataDir);
end
fprintf('batchProcess: %d movie file(s) found.\n', numel(files));

names   = strings(numel(files),1);
nFix    = nan(numel(files),1);
nSac    = nan(numel(files),1);
pctBlk  = nan(numel(files),1);
remSac  = nan(numel(files),1);
remFix  = nan(numel(files),1);
status  = strings(numel(files),1);

for i = 1:numel(files)
    fpath = fullfile(files(i).folder, files(i).name);
    names(i) = string(files(i).name);
    try
        out = processMovie(fpath, fwd{:});
        nFix(i)   = size(out.clean.fixationtimes, 2);
        nSac(i)   = size(out.clean.saccadetimes, 2);
        pctBlk(i) = 100 * mean(out.blink_mask);
        remSac(i) = out.clean.removed_saccades;
        remFix(i) = out.clean.removed_fixations;
        status(i) = "ok";
    catch ME
        status(i) = "ERROR: " + string(ME.message);
        warning('batchProcess:movieFailed', '%s -> %s', files(i).name, ME.message);
    end
end

summary = table(names, nFix, nSac, pctBlk, remSac, remFix, status, ...
    'VariableNames', {'file','nFix','nSac','pctBlink','removedSac','removedFix','status'});

if exist(outDir,'dir') ~= 7, mkdir(outDir); end
writetable(summary, fullfile(outDir, 'batch_summary.csv'));
fprintf('batchProcess: summary written to %s\n', fullfile(outDir, 'batch_summary.csv'));

end
