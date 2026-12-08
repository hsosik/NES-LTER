% SSC noise floor by setting (Dec 2026 scatter study): every FCS file of the 2026
% settings evaluation (220 vs 260 V SSC, Pro and coastal thresholds). Per file, the
% fraction of events with SSC-H but no SSC pulse width (noise) and their SSC-H
% percentiles. Saves output/pro_scatter/ssc_noise_settings.mat (R).
od = fullfile(fileparts(mfilename('fullpath')), '..', 'output', 'pro_scatter'); if ~exist(od, 'dir'), mkdir(od), end
cd_ = fileparts(fileparts(mfilename('fullpath'))); addpath(cd_, fullfile(cd_, '..'));
B='//sosiknas1/lab_data/Attune/2026_settings_evaluation/';
dirs={'underway_original/FCS','underway_original/FCS/asw_original','new_pro_thresh/FCS','new_coastal_thresh/FCS','new_SSC_hv_260/FCS'};
R=table;
for k=1:numel(dirs)
 L=dir([B dirs{k} '/*.fcs']);
 for i=1:numel(L)
  f=[L(i).folder '/' L(i).name]; if ~exist(f,'file'), continue, end
  [d,h]=fca_readfcs(f); pn={h.par.name}; g=@(n) double(d(:,strcmp(pn,n)));
  S=g('SSC-H'); W=g('SSC-W'); BL=g('BL3-H');
  t2=""; t2l=NaN; if isfield(h,'tr2_par'), t2=string(h.tr2_par); t2l=h.tr2_level; end
  nz=W<=0 & S>0;  % height but no pulse width: noise
  q=@(x,p) prctile(x,p);
  R=[R; table(string(dirs{k}),string(L(i).name),h.par(strcmp(pn,'SSC-H')).hv,h.par(strcmp(pn,'BL3-H')).hv,string(h.tr1_par),h.tr1_level,t2,t2l,numel(S), ...
     mean(S<=0),mean(nz),sum(nz),q(S(nz),50),q(S(nz),90),q(S(nz),99),mean(W<10),q(S(W<10&S>0),50),q(S(W<10&S>0),99),datenum([h.date ' ' h.starttime]), ...
     'VariableNames',{'dir','file','hvSSC','hvBL3','tr1','tr1l','tr2','tr2l','n','f_zero','f_noW','n_noW','noW_p50','noW_p90','noW_p99','f_Wlt10','Wlt10_p50','Wlt10_p99','t'})]; %#ok<AGROW>
 end
end
save(fullfile(od, 'ssc_noise_settings.mat'), 'R');
R.file=extractBetween(R.file,'new','_Group')+extractAfter(R.file,'day0_');
disp(sortrows(R(:,[1:9 10:18]),'t'))
