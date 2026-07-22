%% run_ied_NY945.m  --  detect IEDs for NY945 FilmFest Block 2 (full-rate EDF)
%
% Runs both detectors on ALL iEEG channels, monopolar (notched, as-recorded),
% and saves AUTOMATICALLY to:
%     <taskDir>\IEDs\detector_1\   and   <taskDir>\IEDs\detector_2\
% (OutRoot defaults to <taskDir>\IEDs). The full-rate NY945_FilmFest_Block2.EDF
% is used; the downsampled *_512.EDF copies are skipped. Detection times are in
% absolute EDF seconds.
%
% NOTE: Block 1's full-rate EDF is empty (0 bytes) -- only a 512 Hz copy exists.
% To run Block 1 anyway, point taskDir at the BLOCK1 folder and add
% 'SkipDownsampled', false.
%
% This is a large run (1.9 GB, ~2048 Hz, all channels) -- expect several
% minutes. Uncomment the Window line for a quick smoke test first.

addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src', 'ieeg'));

taskDir = ['\\research-cifs.nyumc.org\Research\liua05lab\liua05labspace\' ...
           'R01_Naturalistic_learning\NY945\tasks\NY945_FilmFest_BLOCK2-ECoG'];

R = detectIEDs(taskDir, ...
    'SubID',        'NY945', ...
    'Block',        2, ...
    'Referencing',  'monopolar', ...
    'Detectors',    [1 2], ...
    'Det2Settings', '-k1 3.65 -h 60 -b 15', ...   % -h 60 = US mains
    'DetectorRoot', 'D:\Codes\IED_Detectors', ...
    'BuzcodeRoot',  'D:\Codes\ECoG analysis\buzcode-master');
    % , 'Window', [0 120]);   % <-- uncomment for a quick smoke test
