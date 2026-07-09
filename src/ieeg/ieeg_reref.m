function [data, labels] = ieeg_reref(data, labels, scheme)
%IEEG_REREF  Re-reference iEEG data along electrode shanks.
%
%   [data, labels] = ieeg_reref(data, labels, scheme)
%
%   scheme: 'monopolar' (no change), 'median' (common median reference:
%   subtract across-channel median per sample; aliases 'cmr','commonmedian'),
%   'bipolar' (adjacent contacts), or 'laplacian' (contact minus mean of its
%   two neighbours). Bipolar/laplacian group contacts by shank name parsed
%   from the label (letters + optional prime, then a number, e.g. 'B14', "R'3").
%   'median' keeps channel labels unchanged; bipolar/laplacian rename them.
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
