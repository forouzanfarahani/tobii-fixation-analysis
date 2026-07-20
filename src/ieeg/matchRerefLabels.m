function [keepIdx, keepLab, srcLab] = matchRerefLabels(rerefLabels, wantRaw, scheme)
%MATCHREREFLABELS  Carry an anatomical contact selection through re-referencing.
%
%   [keepIdx, keepLab, srcLab] = matchRerefLabels(rerefLabels, wantRaw, scheme)
%
%   selectContactsByAnatomy returns RAW contact labels ('B3'), because that is
%   what the anatomy table describes. ieeg_reref renames channels:
%       monopolar / median : 'B3'          unchanged
%       laplacian          : 'B3_lap'      centre contact keeps its identity
%       bipolar            : 'B3-B4'       a PAIR, spanning two contacts
%
%   This maps the raw selection onto whatever labels came out of ieeg_reref.
%
%   BIPOLAR IS THE CASE THAT NEEDS THOUGHT. A bipolar channel is the
%   difference of two contacts, so it belongs to one structure only if BOTH
%   contacts are in it. This function keeps a bipolar channel only when both
%   members are in wantRaw. On NY961 shank B that keeps B1-B2, B2-B3, B3-B4
%   (all hippocampus) and drops B4-B5, because B5 is ventricle and white
%   matter. That is the conservative and defensible choice.
%
%   INPUTS
%     rerefLabels : cellstr of labels AFTER ieeg_reref
%     wantRaw     : cellstr of raw contact labels from selectContactsByAnatomy
%     scheme      : the scheme string passed to ieeg_reref
%
%   OUTPUTS
%     keepIdx : row indices into the re-referenced data
%     keepLab : the re-referenced labels kept
%     srcLab  : for each kept channel, the raw contact(s) it came from, as a
%               cellstr. For bipolar this holds both members. Save it so a
%               figure can report the anatomy behind the channel.
%
%   See also SELECTCONTACTSBYANATOMY, IEEG_REREF

wantRaw = cellstr(wantRaw);
norm = @(c) regexprep(cellstr(c), '(?<=\D)0+(?=\d)', '');   % 'B03' -> 'B3'
wantN = norm(wantRaw);

n = numel(rerefLabels);
keepIdx = []; keepLab = {}; srcLab = {};

for i = 1:n
    lab = rerefLabels{i};
    switch lower(scheme)
        case 'bipolar'
            tok = regexp(lab, '^(.+)-(.+)$', 'tokens', 'once');
            if isempty(tok), continue; end
            a = norm(tok(1)); b = norm(tok(2));
            % both members must be in the target structure
            if ismember(a{1}, wantN) && ismember(b{1}, wantN)
                keepIdx(end+1) = i;                       %#ok<AGROW>
                keepLab{end+1} = lab;                     %#ok<AGROW>
                srcLab{end+1}  = {a{1}, b{1}};            %#ok<AGROW>
            end

        case 'laplacian'
            base = regexprep(lab, '_lap$', '');
            base = norm({base}); base = base{1};
            if ismember(base, wantN)
                keepIdx(end+1) = i;                       %#ok<AGROW>
                keepLab{end+1} = lab;                     %#ok<AGROW>
                srcLab{end+1}  = {base};                  %#ok<AGROW>
            end

        otherwise    % monopolar, median/cmr, wmref: labels unchanged
            base = norm({lab}); base = base{1};
            if ismember(base, wantN)
                keepIdx(end+1) = i;                       %#ok<AGROW>
                keepLab{end+1} = lab;                     %#ok<AGROW>
                srcLab{end+1}  = {base};                  %#ok<AGROW>
            end
    end
end

if isempty(keepIdx)
    warning('matchRerefLabels:empty', ...
        ['No re-referenced channels matched the anatomical selection under ' ...
         'scheme "%s". For bipolar this often means the target contacts are ' ...
         'not adjacent, or the neighbouring contact is outside the structure.'], ...
        scheme);
end
end
