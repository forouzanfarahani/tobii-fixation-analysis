%% run_mtl_census.m  --  MTL contact census across all subjects
%
% Pulls out every contact whose PRIMARY (largest) anatomical assignment is
% amygdala / fusiform / hippocampus / parahippocampal / entorhinal at >= 50%,
% for every subject folder under coordRoot, into one spreadsheet with a
% per-contact sheet and a per-subject summary.
%
% Edit the two paths for your machine, then run.

% put src/ieeg (exportMTLContacts + selectContactsByAnatomy) on the path
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src', 'ieeg'));

coordRoot = 'D:\Data\eyetracking_data\dk_d3_T1-based';
outFile   = 'D:\Data\eyetracking_data\dk_d3_T1-based\MTL_contacts_census.xlsx';

[T, S] = exportMTLContacts(coordRoot, outFile, ...
    'Targets',      {'AMY','FUS','HPC','PHG','ENT'}, ...
    'PctThreshold', 50, ...
    'RequireTop',   true, ...
    'Hemisphere',   'both');

disp(S);
