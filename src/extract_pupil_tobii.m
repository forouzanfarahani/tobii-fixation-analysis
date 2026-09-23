function extract_pupil_tobii(varargin)
%EXTRACT_PUPIL_TOBII  Extract pupil size from the Tobii movie *_fix.mat files,
% reusing the SAME blink definition used by the fixation/saccade detection.
%
%   extract_pupil_tobii()                       % processes all *_fix.mat in SACFIX
%   extract_pupil_tobii('SacFix', DIR, 'Out', DIR, 'MakeQC', true/false)
%
% Blink handling (identical to preprocessForClusterFix): the pipeline flags any
% missing-gaze run >= MaxInterpMs (default 100 ms) or touching an edge as a blink
% and stores it in cleanTable.blink. We take that same mask and set the pupil to
% NaN there. Short interior gaps (< MaxInterpMs) are interpolated (pchip), exactly
% as the gaze was, so the pupil trace matches the gaze trace sample-for-sample.
%
% For each movie writes <Out>/<stem>_pupil.csv with columns:
%   timestamp_us  Tobii system time (us)
%   t_s           seconds from movie onset (tobii_ts(1))
%   pupil_mm      raw binocular-mean pupil (mm)
%   pupil_mm_clean pupil with blinks removed + short gaps interpolated
%   pupil_L, pupil_R  per-eye pupil (mm)
%   blink         logical, the saccade-detection blink mask
%   valid         logical, ~blink & finite pupil
% Plus <Out>/pupil_summary.csv (one row per movie) and, if MakeQC, a QC PNG.
%
% Author: Forouzan Farahani

ip=inputParser;
ip.addParameter('SacFix','D:\Data\eyetracking_data\sac_fix');
ip.addParameter('Out','D:\Data\eyetracking_data\pupil');
ip.addParameter('MakeQC',true);
ip.parse(varargin{:}); opt=ip.Results;
if ~isfolder(opt.Out), mkdir(opt.Out); end
qcdir=fullfile(opt.Out,'qc'); if opt.MakeQC && ~isfolder(qcdir), mkdir(qcdir); end

files=dir(fullfile(opt.SacFix,'*_fix.mat'));
fprintf('extract_pupil_tobii: %d fix.mat files in %s\n', numel(files), opt.SacFix);
S=table();

for k=1:numel(files)
  stem=erase(files(k).name,'_fix.mat');
  fp=fullfile(files(k).folder,files(k).name);
  try
    M=load(fp,'cleanTable','blink_mask','tobii_ts','params');
  catch me
    fprintf('  %-40s load failed: %s\n', stem, me.message); continue;
  end
  if ~isfield(M,'cleanTable'), fprintf('  %-40s no cleanTable, skip\n', stem); continue; end
  ct=M.cleanTable;
  % sample rate + gap threshold from the params actually used (fallback 120/100)
  fs=120; if isfield(M,'params')&&isfield(M.params,'SampleRate'), fs=M.params.SampleRate; end
  maxMs=100;
  if isfield(M,'params')&&isfield(M.params,'ppArgs')
    pa=M.params.ppArgs; j=find(strcmpi(pa,'MaxInterpMs'),1); if ~isempty(j), maxMs=pa{j+1}; end
  end
  maxGap=floor(maxMs/1000*fs);

  % blink mask = the saccade-detection blink (same definition)
  if ismember('blink', ct.Properties.VariableNames), blink=logical(ct.blink);
  elseif isfield(M,'blink_mask'), blink=logical(M.blink_mask(:));
  else, fprintf('  %-40s no blink info, skip\n', stem); continue; end

  pupil=double(ct.pupil); pupilL=double(ct.pupil_L); pupilR=double(ct.pupil_R);
  ts=double(ct.timestamp);
  onset=ts(1); if isfield(M,'tobii_ts')&&~isempty(M.tobii_ts), onset=double(M.tobii_ts(1)); end
  t_s=(ts-onset)/1e6;

  % clean: drop pupil in blink windows, then interpolate ONLY short interior gaps
  pc=pupil; pc(blink)=NaN;
  miss=isnan(pc); n=numel(pc);
  d=diff([false;miss(:);false]); rs=find(d==1); re=find(d==-1)-1; rl=re-rs+1;
  isEdge=(rs==1)|(re==n); interior=miss;
  for i=find((isEdge(:)'|rl(:)'>=maxGap)), interior(rs(i):re(i))=false; end % keep long/edge NaN
  valididx=~isnan(pc); xi=(1:n).';
  if any(interior) && sum(valididx)>1
    pc(interior)=interp1(xi(valididx),pc(valididx),xi(interior),'pchip');
  end
  valid=~blink & isfinite(pc);

  % per-movie CSV
  T=table(ts(:),t_s(:),pupil(:),pc(:),pupilL(:),pupilR(:),blink(:),valid(:), ...
    'VariableNames',{'timestamp_us','t_s','pupil_mm','pupil_mm_clean','pupil_L','pupil_R','blink','valid'});
  writetable(T,fullfile(opt.Out,[stem '_pupil.csv']));

  % parse subject/block/movie for the summary (subject = everything before _movie_block)
  subC=regexp(stem,'^(.*?)_movie_block','tokens','once'); if isempty(subC), subC={stem}; end; sub=string(subC{1});
  bm=regexp(stem,'block_(\d+)_movie_(\d+)','tokens','once');
  blkN=NaN; movN=NaN; if ~isempty(bm), blkN=str2double(bm{1}); movN=str2double(bm{2}); end
  S=[S; table(sub, blkN, movN, height(T), fs, mean(blink), mean(valid), ...
      mean(pc(valid),'omitnan'), median(pc(valid),'omitnan'), ...
      'VariableNames',{'subject','block','movie','n','fs','frac_blink','frac_valid','mean_pupil_mm','median_pupil_mm'})]; %#ok<AGROW>

  if opt.MakeQC
    f=figure('Position',[40 40 1100 350],'Color','w','Visible','off'); hold on;
    % shade blink windows
    dd=diff([false;blink(:);false]); bs=find(dd==1); be=find(dd==-1)-1; yl=[min(pc)-0.2 max(pc)+0.2];
    for i=1:numel(bs), patch(t_s([bs(i) be(i) be(i) bs(i)]),[yl(1) yl(1) yl(2) yl(2)],[.85 .85 .85],'EdgeColor','none'); end
    plot(t_s,pupil,'Color',[.7 .3 .3],'LineWidth',.4);
    plot(t_s,pc,'Color',[.1 .1 .5],'LineWidth',.9);
    xlim([t_s(1) t_s(end)]); if all(isfinite(yl))&&yl(2)>yl(1), ylim(yl); end
    xlabel('s from movie onset'); ylabel('pupil (mm)');
    title(sprintf('%s  |  %.0f%% blink  (grey=blink, red=raw, blue=clean)',stem,100*mean(blink)),'Interpreter','none','FontSize',9);
    exportgraphics(f,fullfile(qcdir,[stem '_pupil.png']),'Resolution',120); close(f);
  end
  fprintf('  %-40s n=%d  blink=%.1f%%  meanPupil=%.2fmm\n', stem, height(T), 100*mean(blink), mean(pc(valid),'omitnan'));
end
writetable(S,fullfile(opt.Out,'pupil_summary.csv'));
fprintf('DONE. wrote %d pupil CSVs + pupil_summary.csv to %s\n', numel(files), opt.Out);
end
