function S = filterIEDs(taskDir, varargin)
%FILTERIEDS  Rule-based cleanup of detectIEDs output into *_clean.csv.
%
%   S = filterIEDs(taskDir, ...)
%
%   Loads <taskDir>/IEDs/detector_1|2 output and removes events by rules,
%   reporting how many each rule drops, then writes cleaned per-detector CSVs
%   to <taskDir>/IEDs/filtered:
%       <sub>_block<b>_detector1_clean.csv / _detector2_clean.csv
%
%   Rules (applied in this order; all default to off / no-op):
%     DropChannels       remove events on these channel labels (bad channels)
%     MinDet1Power       keep det1 events with peakNormedPower >= this
%     MinDet2Weight      keep det2 events with weight >= this
%     RequireCoDetected  keep only events the OTHER detector also flagged on the
%                        same channel within ConcordanceTolMs
%     RequireField       keep only events with a co-occurring detection (either
%                        detector) on a same-shank neighbour (+/-NeighborSpan
%                        contacts) within FieldTolMs -- i.e. a spatial field
%
%   NAME-VALUE (defaults)
%     'IEDsRoot'          ''      default <taskDir>/IEDs
%     'DropChannels'      {}      cellstr / string of channel labels
%     'MinDet1Power'      0       peakNormedPower floor for detector 1
%     'MinDet2Weight'     0       weight floor for detector 2
%     'RequireCoDetected' false
%     'ConcordanceTolMs'  50
%     'RequireField'      false
%     'NeighborSpan'      1       how many adjacent contacts count as neighbours
%     'FieldTolMs'        50
%
%   Returns S with the kept tables and the attrition counts.
%
%   See also DETECTIEDS, REVIEWIEDS, SCROLLIEDS

ip = inputParser;
ip.addParameter('IEDsRoot','');
ip.addParameter('DropChannels',{});
ip.addParameter('MinDet1Power',0);
ip.addParameter('MinDet2Weight',0);
ip.addParameter('RequireCoDetected',false);
ip.addParameter('ConcordanceTolMs',50);
ip.addParameter('RequireField',false);
ip.addParameter('NeighborSpan',1);
ip.addParameter('FieldTolMs',50);
ip.parse(varargin{:});
opt = ip.Results;

iedRoot = opt.IEDsRoot; if isempty(iedRoot), iedRoot = fullfile(taskDir,'IEDs'); end
[lab1,t1,a1,meta1] = loadOne(fullfile(iedRoot,'detector_1'), 1);
[lab2,t2,a2,meta2] = loadOne(fullfile(iedRoot,'detector_2'), 2);
assert(~isempty(meta1) || ~isempty(meta2), ...
    'No detector output under %s (run detectIEDs first).', iedRoot);
meta = meta1; if isempty(meta), meta = meta2; end
stem = sprintf('%s_block%d', meta.subID, meta.block);
drop = string(opt.DropChannels);
tolC = opt.ConcordanceTolMs/1000;
tolF = opt.FieldTolMs/1000;

keep1 = true(numel(t1),1); keep2 = true(numel(t2),1);
rep = {};  % {rule, det1_remaining, det2_remaining}
rep(end+1,:) = {'start', sum(keep1), sum(keep2)};

% --- drop channels ---
if ~isempty(drop)
    keep1 = keep1 & ~ismember(lab1, drop);
    keep2 = keep2 & ~ismember(lab2, drop);
    rep(end+1,:) = {'drop channels', sum(keep1), sum(keep2)};
end
% --- amplitude / weight floor ---
if opt.MinDet1Power>0 || opt.MinDet2Weight>0
    keep1 = keep1 & a1 >= opt.MinDet1Power;
    keep2 = keep2 & a2 >= opt.MinDet2Weight;
    rep(end+1,:) = {'amplitude floor', sum(keep1), sum(keep2)};
end
% snapshot survivors for cross-detector rules
s1 = keep1; s2 = keep2;
% --- require co-detection ---
if opt.RequireCoDetected
    c1 = hasMatch(lab1, t1, lab2(s2), t2(s2), tolC);
    c2 = hasMatch(lab2, t2, lab1(s1), t1(s1), tolC);
    keep1 = keep1 & c1; keep2 = keep2 & c2;
    rep(end+1,:) = {'require co-detected', sum(keep1), sum(keep2)};
    s1 = keep1; s2 = keep2;
end
% --- require spatial field ---
if opt.RequireField
    poolLab = [lab1(s1); lab2(s2)]; poolT = [t1(s1); t2(s2)];
    f1 = hasField(lab1, t1, poolLab, poolT, opt.NeighborSpan, tolF);
    f2 = hasField(lab2, t2, poolLab, poolT, opt.NeighborSpan, tolF);
    keep1 = keep1 & f1; keep2 = keep2 & f2;
    rep(end+1,:) = {'require spatial field', sum(keep1), sum(keep2)};
end

% ---- report ----
fprintf('\n============ filterIEDs attrition ============\n');
fprintf('%-22s %8s %8s\n','rule','det1','det2');
for i=1:size(rep,1)
    fprintf('%-22s %8d %8d\n', rep{i,1}, rep{i,2}, rep{i,3});
end
fprintf('==============================================\n');

% ---- write ----
outF = fullfile(iedRoot,'filtered'); if exist(outF,'dir')~=7, mkdir(outF); end
T1 = table(lab1(keep1), t1(keep1), a1(keep1), 'VariableNames', {'label','t_sec','peakNormedPower'});
T2 = table(lab2(keep2), t2(keep2), a2(keep2), 'VariableNames', {'label','t_sec','weight'});
writetable(T1, fullfile(outF, sprintf('%s_detector1_clean.csv', stem)));
writetable(T2, fullfile(outF, sprintf('%s_detector2_clean.csv', stem)));
fprintf('Wrote cleaned CSVs -> %s\n', outF);

S = struct('det1',T1, 'det2',T2, 'report',{rep});
end

% ============================ local helpers ==============================
function [lab,t,a,meta] = loadOne(folder, detNum)
lab = strings(0,1); t = []; a = []; meta = [];
f = dir(fullfile(folder, sprintf('*_detector%d.mat', detNum)));
if isempty(f), return; end
M = load(fullfile(f(1).folder, f(1).name));
if isfield(M,'meta'), meta = M.meta; end
if detNum==1 && isfield(M,'T1') && ~isempty(M.T1)
    lab = string(M.T1.label); t = M.T1.peak_sec; a = M.T1.peakNormedPower;
elseif detNum==2 && isfield(M,'T2') && ~isempty(M.T2)
    lab = string(M.T2.label); t = M.T2.pos_sec;
    if ismember('weight', M.T2.Properties.VariableNames), a = M.T2.weight; else, a = M.T2.type_con; end
end
end

function tf = hasMatch(labA, tA, labB, tB, tol)
tf = false(numel(tA),1);
for i = 1:numel(tA)
    m = labB==labA(i);
    if any(m) && min(abs(tB(m)-tA(i))) <= tol, tf(i) = true; end
end
end

function tf = hasField(labA, tA, poolLab, poolT, span, tol)
tf = false(numel(tA),1);
for i = 1:numel(tA)
    nb = neighborLabels(labA(i), span);
    if isempty(nb), continue; end
    m = ismember(poolLab, nb);
    if any(m) && min(abs(poolT(m)-tA(i))) <= tol, tf(i) = true; end
end
end

function nb = neighborLabels(lab, span)
nb = strings(0,1);
tok = regexp(char(lab), '^([A-Za-z]+''?)(\d+)$', 'tokens', 'once');
if isempty(tok), return; end
sh = tok{1}; num = str2double(tok{2});
for d = [-span:-1, 1:span]
    nb(end+1,1) = string(sprintf('%s%d', sh, num+d)); %#ok<AGROW>
end
end
