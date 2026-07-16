function EEG = eeg_checkset(EEG, varargin)
%EEG_CHECKSET  Passthrough shim.
%
%   Unfold bundles only a PARTIAL EEGLAB (eeg_emptyset exists, eeg_checkset does
%   not). unfold_saccade_theta builds a valid EEG struct by hand and pre-sorts
%   events, so the consistency check eeg_checkset normally performs is already
%   satisfied. This shim exists only so any INTERNAL uf_* call to eeg_checkset
%   resolves instead of erroring. It does nothing but return the struct.
%
%   If you later install the real EEGLAB, put it EARLIER on the path than this
%   file, or delete this shim, so the genuine eeg_checkset is used.

% no-op: return EEG unchanged
end
