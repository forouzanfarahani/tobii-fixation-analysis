function [edfSec, edfSample] = tobiiToEDF(tobii_us, movieStartSec, tobiiOnsetUs, fs)
%TOBIITOEDF  Map Tobii system-time to EDF time using the movie-onset anchor.
%
%   [edfSec, edfSample] = tobiiToEDF(tobii_us, movieStartSec, tobiiOnsetUs, fs)
%
%   ANCHOR: at each movie's onset the two clocks read the same instant --
%       EDF   time = movieStartSec   (= movie_on_t from the film_times file)
%       Tobii time = tobiiOnsetUs    (= tobii_ts(1), first TOBII_system_time)
%   so any Tobii timestamp maps to EDF time by:
%       edfSec = movieStartSec + (tobii_us - tobiiOnsetUs)/1e6
%
%   This is the single-anchor map (assumes no clock drift within a movie); it
%   is exact at onset and good to a few ms over a short movie. For long movies
%   a drift-corrected linear fit from the per-second Tobii triggers can replace
%   it without changing callers.
%
%   INPUTS
%     tobii_us      : Tobii system timestamp(s), microseconds (scalar or vector)
%     movieStartSec : movie onset in EDF seconds (loadMovieWindow startSec)
%     tobiiOnsetUs  : movie onset in Tobii us (tobii_ts(1) from the _fix.mat)
%     fs            : EDF sample rate (Hz), only needed for edfSample
%
%   OUTPUTS
%     edfSec    : event time(s) in EDF seconds
%     edfSample : 1-based absolute EDF sample index (round(edfSec*fs)+1)

edfSec = movieStartSec + (double(tobii_us) - double(tobiiOnsetUs)) / 1e6;
if nargout > 1
    edfSample = round(edfSec * fs) + 1;
end
end
