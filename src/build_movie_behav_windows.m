%% build_movie_behav_windows.m - movie-watching behavioural windows for clustering.
% Per 5 s window: mean saccade amplitude, mean fixation duration (ms),
% mean |d(pupil)/dt| (blinks removed via the SAME saccade-detection blink mask).
% Pools Tobii movie *_fix.mat across subjects with >70% valid data.
clear; clc;
SACFIX='D:\Data\eyetracking_data\sac_fix';
OUT='D:\Data\eyetracking_data\pupil\movie_behav_windows_pooled.csv';
WIN=5.0; MINFIX=3; MINSAC=2; MOVIE_MIN_VALID=0.70;
KEEP=["NY960","H045H","NY962","H047H","NY950","NY941","H042H","NY969","NY975","NY939", ...
      "NY976","NY983","NY963","H048H","NY797_2","NY797","NY922","NY980","H046H","H043H", ...
      "NY985","NY992","NY946","NY961","NY952","H044H","NY966","NY924","NY1005","NY974", ...
      "NY931","NY956","NY925","NY703_2","NY945","NY949"];

files=dir(fullfile(SACFIX,'*_fix.mat'));
ALL=table();
for k=1:numel(files)
  stem=erase(files(k).name,'_fix.mat');
  subC=regexp(stem,'^(.*?)_movie_block','tokens','once'); if isempty(subC), continue; end
  sub=string(subC{1}); if ~ismember(sub,KEEP), continue; end
  bm=regexp(stem,'block_(\d+)_movie_(\d+)','tokens','once'); if isempty(bm), continue; end
  blkN=str2double(bm{1}); movN=str2double(bm{2});
  M=load(fullfile(files(k).folder,files(k).name),'events','cleanTable','tobii_ts');
  if ~isfield(M,'events')||~isfield(M,'cleanTable'), continue; end
  E=M.events; E.type=string(E.type); ct=M.cleanTable;
  if ~ismember('blink',ct.Properties.VariableNames), continue; end
  blink=logical(ct.blink); pupil=double(ct.pupil);
  fracValid=mean(~blink & isfinite(pupil));
  if fracValid < MOVIE_MIN_VALID, continue; end     % drop bad movies even in kept subjects

  % pupil time from movie onset (align to events.start_s)
  onset=ct.timestamp(1); if isfield(M,'tobii_ts')&&~isempty(M.tobii_ts), onset=double(M.tobii_ts(1)); end
  pt=(double(ct.timestamp)-onset)/1e6;
  fs=120; dt=[diff(pt);NaN];
  pc=pupil; pc(blink)=NaN;
  d=abs([diff(pupil)./diff(pt);NaN]); d(~(~blink&[~blink(2:end);false]&dt>0&dt<0.05))=NaN;

  % events
  isF=E.type=="fixation"; isS=E.type=="saccade";
  ft=double(E.start_s(isF)); fd=double(E.dur_ms(isF));
  st=double(E.start_s(isS)); sa=double(E.amplitude(isS));
  if numel(ft)<MINFIX, continue; end
  edges=min(ft):WIN:max(ft);
  rows=[];
  for e=1:numel(edges)-1
    a=edges(e); z=edges(e+1);
    mf=ft>=a&ft<z; if sum(mf)<MINFIX, continue; end
    ms=st>=a&st<z; if sum(ms)<MINSAC, continue; end
    pm=pt>=a&pt<z&isfinite(d); if sum(pm)<round(0.3*WIN*fs), continue; end
    rows=[rows; blkN, movN, a, mean(sa(ms)), mean(fd(mf)), mean(d(pm))]; %#ok<AGROW>
  end
  if isempty(rows), continue; end
  T=array2table(rows,'VariableNames',{'block','movie','t_start','mean_amp','fix_dur','pupil_rate'});
  T.subject=repmat(sub,height(T),1);
  ALL=[ALL;T]; %#ok<AGROW>
  fprintf('%-28s valid=%.0f%%  windows=%d\n', stem, 100*fracValid, height(T));
end
writetable(ALL,OUT);
us=unique(ALL.subject);
fprintf('\npooled movie windows: %d from %d subjects\nsaved %s\nDONE\n', height(ALL), numel(us), OUT);
