function [data, labels] = ieeg_reref(data, labels, scheme, wmRefMap)
%IEEG_REREF  Re-reference iEEG data along electrode shanks.
%
%   [data, labels] = ieeg_reref(data, labels, scheme)
%   [data, labels] = ieeg_reref(data, labels, 'wmref', wmRefMap)
%
%   scheme: 'monopolar' (no change), 'median' (common median reference:
%   subtract across-channel median per sample; aliases 'cmr','commonmedian'),
%   'bipolar' (adjacent contacts), 'laplacian' (contact minus mean of its two
%   neighbours), or 'wmref' (subtract a chosen white-matter contact per shank).
%   Bipolar/laplacian group contacts by shank name parsed from the label
%   (letters + optional prime, then a number, e.g. 'B14', "R'3").
%   'median' and 'wmref' keep channel labels unchanged; bipolar/laplacian
%   rename them.
%
%   wmRefMap (required for 'wmref'): Nx2 cell array mapping each shank to the
%   contact used as its white-matter reference, e.g.
%       {'A','A3'; 'B','B2'; "A'","A'2"}
%   Every channel on shank X has contact wmRefMap{X} subtracted from it. The
%   WM reference contacts themselves, and any channel whose shank has no entry,
%   are dropped from the output.
%
%   data   : channels x time
%   labels : cellstr of channel labels (parallel to rows of data)

if nargin < 4, wmRefMap = {}; end
%
%   data   : channels x time
%   labels : cellstr of channel labels (parallel to rows of data)

switch lower(scheme)
    case 'monopolar'
        return;
    case {'median','cmr','commonmedian'}
        % Common median reference: subtract the across-channel median at each
        % time sample from every channel. Robust to a few bad channels.
        % Computed over channels with no NaN/Inf; those are left unchanged.
        good = all(isfinite(data), 2);
        if ~any(good), return; end
        ref = median(data(good, :), 1);        % 1 x time
        data(good, :) = data(good, :) - ref;
        % labels unchanged
    case 'bipolar'
        [data, labels] = reref(data, labels, 'bipolar');
    case 'laplacian'
        [data, labels] = reref(data, labels, 'laplacian');
    case 'wmref'
        assert(~isempty(wmRefMap), 'ieeg_reref:wmref needs a shank->WM-contact map (4th arg).');
        [data, labels] = wmReref(data, labels, wmRefMap);
    otherwise
        error('ieeg_reref:scheme', 'Unknown referencing scheme: %s', scheme);
end
end

% -------------------------------------------------------------------------
function [out, outLab] = reref(data, labels, mode)
nCh = numel(labels);
shank   = strings(nCh, 1);
contact = nan(nCh, 1);
for i = 1:nCh
    tok = regexp(labels{i}, '^([A-Za-z]+''?)(\d+)$', 'tokens', 'once');
    if ~isempty(tok), shank(i) = tok{1}; contact(i) = str2double(tok{2}); end
end

outData = {}; outLab = {};
uShanks = unique(shank(shank ~= ""));
for s = 1:numel(uShanks)
    idx = find(shank == uShanks(s));
    [num, ord] = sort(contact(idx));
    idxSorted  = idx(ord);
    switch mode
        case 'bipolar'
            for k = 1:numel(idxSorted)-1
                if num(k+1) ~= num(k) + 1, continue; end   % require adjacency
                outData{end+1,1} = data(idxSorted(k),:) - data(idxSorted(k+1),:); %#ok<AGROW>
                outLab{end+1,1}  = sprintf('%s-%s', labels{idxSorted(k)}, labels{idxSorted(k+1)}); %#ok<AGROW>
            end
        case 'laplacian'
            for k = 2:numel(idxSorted)-1
                if num(k)-num(k-1) ~= 1 || num(k+1)-num(k) ~= 1, continue; end
                outData{end+1,1} = data(idxSorted(k),:) - ...
                    (data(idxSorted(k-1),:) + data(idxSorted(k+1),:))/2; %#ok<AGROW>
                outLab{end+1,1}  = sprintf('%s_lap', labels{idxSorted(k)}); %#ok<AGROW>
            end
    end
end
out = cell2mat(outData);
end

% -------------------------------------------------------------------------
function [out, outLab] = wmReref(data, labels, wmRefMap)
% Subtract each shank's designated white-matter contact from its channels.
% Removes shared/volume-conducted signals (e.g. the saccadic spike artifact)
% while preserving local activity. WM reference contacts and channels on
% shanks without a mapping are dropped.
wmShanks = string(wmRefMap(:,1));
wmLabels = string(wmRefMap(:,2));

% resolve each shank's WM contact to a data row
wmRow = containers.Map('KeyType','char','ValueType','double');
isWm  = false(numel(labels),1);
for r = 1:numel(wmLabels)
    ri = find(strcmp(labels, char(wmLabels(r))), 1);
    if isempty(ri)
        warning('ieeg_reref:wmref', 'WM contact "%s" not found — shank %s left unreferenced', ...
            wmLabels(r), wmShanks(r));
        continue;
    end
    wmRow(char(wmShanks(r))) = ri;
    isWm(ri) = true;
end

out = data; keep = true(numel(labels),1);
for i = 1:numel(labels)
    tok = regexp(labels{i}, '^([A-Za-z]+''?)\d+', 'tokens', 'once');
    if isempty(tok), keep(i) = false; continue; end
    sh = tok{1};
    if isKey(wmRow, sh)
        out(i,:) = data(i,:) - data(wmRow(sh),:);   % read original data, write copy
    else
        keep(i) = false;                             % no WM ref for this shank
    end
end
keep = keep & ~isWm;                                 % drop the WM contacts themselves
out    = out(keep,:);
outLab = labels(keep);
end
