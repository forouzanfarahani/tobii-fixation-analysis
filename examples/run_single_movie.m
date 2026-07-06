%% run_single_movie.m
% Example: run the full fixation/saccade pipeline on one movie recording.
%
% Adjust the paths, then run. Requires the Signal Processing Toolbox
% (resample/filtfilt/fir2) and Statistics Toolbox (kmeans, used by ClusterFix).

% --- Make the pipeline + ClusterFix visible on the path -------------------
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
addpath(fullfile(here, '..', 'external'));   % ClusterFix.m

% --- Point at one gaze file -----------------------------------------------
gazePath = fullfile(here, '..', 'data', ...
    'NY931_movie_block_1_movie_1_gazedata.mat');

% --- Run ------------------------------------------------------------------
out = processMovie(gazePath, ...
    'OutDir',        fullfile(here, '..', 'results'), ...
    'PreStim',       0.2, ...     % seconds kept before movie onset
    'MaxInterpMs',   100, ...     % gaps >= this are flagged as blinks
    'BlinkMarginMs', 25, ...      % trim eyelid artifact around blinks
    'MakeQCPlot',    true);

% --- Peek at the results --------------------------------------------------
fprintf('\nFixations: %d\nSaccades:  %d\n', ...
    size(out.clean.fixationtimes,2), size(out.clean.saccadetimes,2));
fprintf('QC figure: %s\n', out.qcPlot);

%% Batch over every movie under data/
% summary = batchProcess(fullfile(here, '..', 'data'), ...
%     'OutDir', fullfile(here, '..', 'results'), 'BlinkMarginMs', 25);
% disp(summary);
