function summary = batchFaceCategorize(fixDir, faceDir, logDir, outDir, varargin)
%BATCHFACECATEGORIZE  Run face categorization over every processed movie.
%
%   summary = batchFaceCategorize(fixDir, faceDir, logDir, outDir, ...)
%
%   For every '<stem>_fix.mat' in fixDir, finds the block/movie face-annotation
%   CSV in faceDir (annotations are per movie, shared across subjects) and the
%   per-subject '<stem>_log.mat' in logDir, runs categorizeFixationsFace, and
%   writes per-movie '<stem>_face.mat' / '_face.csv' (+ QC png) into outDir.
%   Movies already done are skipped unless 'Overwrite', true.
%
%   INPUTS
%     fixDir  : folder of '*_fix.mat'  (e.g. ...\sac_fix)
%     faceDir : folder of 'face_block_B_movie_M_annotations.csv'
%     logDir  : folder of '*_log.mat'
%     outDir  : where per-movie face files go (e.g. ...\face_fix)
%
%   COMMON OPTIONS (forwarded to categorizeFixationsFace)
%     'Overwrite'          false
%     'Margin'             25
%     'AmbiguousBufferPx'  25
%     'MinFaceSizePx'      0     (drop faces smaller than this; min side, px)
%     'RelMargin'          0     (size-relative margin; see categorizeFixationsFace)
%     'QCFrames'           1     (fewer per movie in batch to save time)
%
%   OUTPUT
%     summary : one row per movie (file, nFix, nOnFace, propOnFace,
%               propTimeOnFace, nAmbiguous, meanFaceCoverage, propOnFaceInArea,
%               status). Written
%               to <outDir>\batch_face_summary.csv.

ip = inputParser; ip.KeepUnmatched = true;
ip.addParameter('Overwrite', false);
ip.addParameter('QCFrames', 1);
ip.parse(varargin{:});
overwrite = ip.Results.Overwrite;
fwd = reshape([fieldnames(ip.Unmatched) struct2cell(ip.Unmatched)].', 1, []);
fwd = [fwd, {'QCFrames', ip.Results.QCFrames}];

for D = {fixDir, faceDir, logDir}
    if exist(D{1},'dir') ~= 7, error('batchFaceCategorize:noDir','Not a folder: %s', D{1}); end
end
if exist(outDir,'dir') ~= 7, mkdir(outDir); end

files = dir(fullfile(fixDir, '*_fix.mat'));
if isempty(files), error('batchFaceCategorize:noFiles','No *_fix.mat in %s', fixDir); end
fprintf('batchFaceCategorize: %d movie(s) in %s\n', numel(files), fixDir);

n = numel(files);
[names, status] = deal(strings(n,1));
[nFix, nOn, pOn, pTime, nAmb, pCov, pInA] = deal(nan(n,1));

for i = 1:n
    fixPath = fullfile(files(i).folder, files(i).name);
    stem = regexprep(files(i).name, '_fix\.mat$', '');
    names(i) = string(stem);

    % block/movie -> annotation file (shared across subjects)
    bm = regexp(stem, 'block_(\d+)_movie_(\d+)', 'tokens', 'once');
    if isempty(bm)
        status(i) = "ERROR: cannot parse block/movie from stem";
        fprintf('[%d/%d] %s -> ERROR (stem)\n', i, n, stem); continue;
    end
    facePath = fullfile(faceDir, sprintf('face_block_%s_movie_%s_annotations.csv', bm{1}, bm{2}));
    logPath  = fullfile(logDir,  [stem '_log.mat']);
    outMat   = fullfile(outDir,  [stem '_face.mat']);

    fprintf('[%d/%d] %s ... ', i, n, stem);

    if ~overwrite && exist(outMat,'file') == 2
        try
            R = load(outMat, 'summary'); s = R.summary;
            nFix(i)=s.n_fixations; nOn(i)=s.n_on_face; pOn(i)=s.prop_on_face;
            pTime(i)=s.prop_time_on_face; nAmb(i)=s.n_ambiguous;
            if isfield(s,'mean_face_coverage'), pCov(i)=s.mean_face_coverage; end; if isfield(s,'prop_on_face_in_area'), pInA(i)=s.prop_on_face_in_area; end
        catch, end
        status(i) = "skipped"; fprintf('skipped (done)\n'); continue;
    end
    if exist(facePath,'file') ~= 2
        status(i) = "ERROR: missing annotation " + string(sprintf('face_block_%s_movie_%s_annotations.csv', bm{1}, bm{2}));
        fprintf('ERROR (no annotation)\n'); continue;
    end
    if exist(logPath,'file') ~= 2
        status(i) = "ERROR: missing log " + string([stem '_log.mat']);
        fprintf('ERROR (no log)\n'); continue;
    end

    try
        [~, s] = categorizeFixationsFace(fixPath, facePath, logPath, 'OutDir', outDir, fwd{:});
        nFix(i)=s.n_fixations; nOn(i)=s.n_on_face; pOn(i)=s.prop_on_face;
        pTime(i)=s.prop_time_on_face; nAmb(i)=s.n_ambiguous;
        if isfield(s,'mean_face_coverage'), pCov(i)=s.mean_face_coverage; end; if isfield(s,'prop_on_face_in_area'), pInA(i)=s.prop_on_face_in_area; end
        status(i) = "ok"; fprintf('ok\n');
    catch ME
        status(i) = "ERROR: " + string(ME.message);
        fprintf('ERROR\n');
        warning('batchFaceCategorize:failed', '%s -> %s', stem, ME.message);
    end
end

summary = table(names, nFix, nOn, pOn, pTime, nAmb, pCov, pInA, status, ...
    'VariableNames', {'file','nFix','nOnFace','propOnFace','propTimeOnFace','nAmbiguous','meanFaceCoverage','propOnFaceInArea','status'});
writetable(summary, fullfile(outDir, 'batch_face_summary.csv'));
fprintf('batchFaceCategorize: %d ok, %d skipped, %d errors -> %s\n', ...
    sum(status=="ok"), sum(status=="skipped"), sum(startsWith(status,"ERROR")), ...
    fullfile(outDir, 'batch_face_summary.csv'));

end
