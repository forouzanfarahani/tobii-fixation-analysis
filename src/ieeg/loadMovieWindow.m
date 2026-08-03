function [startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum)
%LOADMOVIEWINDOW  EDF time window for one movie from a film_times file.
%
%   [startSec, endSec, info] = loadMovieWindow(timesDir, subID, block, movieNum)
%
%   Reads '<subID>_film_times_block_<block>_*.mat' in timesDir (the trailing
%   number is the sample rate, e.g. 2048) and returns the movie's on/off time
%   in EDF SECONDS. These files list, per movie in the block:
%       movie_idx, movie_on_t/off_t (s), movie_on_id/off_id (EDF samples)
%
%   OUTPUTS
%     startSec, endSec : movie on/off in EDF seconds (use to window the EDF).
%     info : struct with .fs, .onSample, .offSample, .durationSec, and .all
%            (table of every movie in the block, for reference).
%
%   Note: this gives the movie window in EDF time. To event-lock eye events,
%   map each event's Tobii time to EDF via:
%       edf_sec = startSec + (event_tobii_us - tobii_ts(1))/1e6
%   (tobii_ts(1) = movie onset in Tobii time, from the movie's _fix.mat/log).

pat   = sprintf('%s_film_times_block_%d_*.mat', subID, block);
files = dir(fullfile(timesDir, pat));
if isempty(files)
    error('loadMovieWindow:noFile', 'No file matching %s in %s', pat, timesDir);
end
if numel(files) > 1
    % The trailing number in the filename is the sample rate, so a folder
    % holding both a 2048 and a 512 trigger file matches twice and we would
    % silently take whichever the OS listed first. movie_on_t/off_t are in
    % SECONDS and therefore rate-invariant, so the window is fine either way,
    % but info.fs (derived from movie_on_id) will describe the chosen file.
    warning('loadMovieWindow:multipleMatches', ...
        '%d files match %s; using %s. Others: %s', numel(files), pat, ...
        files(1).name, strjoin({files(2:end).name}, ', '));
end
F = load(fullfile(files(1).folder, files(1).name));

req = {'movie_idx','movie_on_t','movie_off_t','movie_on_id','movie_off_id'};
missing = req(~isfield(F, req));
if ~isempty(missing)
    error('loadMovieWindow:badFile', 'Missing fields: %s', strjoin(missing, ', '));
end

idx = double(F.movie_idx(:));
j   = find(idx == movieNum, 1);
if isempty(j)
    error('loadMovieWindow:noMovie', ...
        'Movie %d not in block %d (available: %s)', movieNum, block, mat2str(idx.'));
end

startSec = double(F.movie_on_t(j));
endSec   = double(F.movie_off_t(j));

onSample  = double(F.movie_on_id(j));
offSample = double(F.movie_off_id(j));
fs = round(onSample / startSec);          % ids are EDF sample indices

info = struct();
info.fs          = fs;
info.onSample    = onSample;
info.offSample   = offSample;
info.durationSec = endSec - startSec;
info.all = table(idx, F.movie_on_t(:), F.movie_off_t(:), ...
    F.movie_off_t(:)-F.movie_on_t(:), ...
    'VariableNames', {'movie','on_t','off_t','dur_s'});

end
