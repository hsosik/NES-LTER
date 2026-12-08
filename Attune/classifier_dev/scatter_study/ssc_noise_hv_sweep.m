% SSC noise vs SSC voltage (Dec 2026 scatter study): bead_hv_experiment2 sweeps
% (SSC 150-270 V). Per file, the 0.5 um bead position and SSC-H of events well
% below it (noise / debris). Saves output/pro_scatter/ssc_noise_hv_sweep.mat (R).
od = fullfile(fileparts(mfilename('fullpath')), '..', 'output', 'pro_scatter'); if ~exist(od, 'dir'), mkdir(od), end
cd_ = fileparts(fileparts(mfilename('fullpath'))); addpath(cd_, fullfile(cd_, '..'));
D={'//sosiknas1/Lab_data/Attune/ATX_FSC_misc_experiments/bead_hv_experiment2/', 'Bead hv experiment 2 with Kevin_Group_day0_Bead hv experiment 2 %d.fcs'; ...
   '//sosiknas1/Lab_data/Attune/ATX_FSC_misc_experiments/bead_hv_experiment2/FCB_bead_hv_experiment1_with kevin_mira/', 'FCB_Bead hv experiment 2 with Kevin+Mira(1)_Group_day0_Bead hv experiment 2 %d.fcs'};
R=table;
for s=1:2
 for v=150:10:270
  f=[D{s,1} sprintf(D{s,2},v)]; if ~exist(f,'file'), fprintf('missing %s\n',f); continue, end
  [d,h]=fca_readfcs(f); pn={h.par.name}; g=@(n) double(d(:,strcmp(pn,n)));
  S=g('SSC-H'); W=g('SSC-W'); hv=h.par(strcmp(pn,'SSC-H')).hv;
  t2=''; if isfield(h,'tr2_par'), t2=sprintf('%s %g',h.tr2_par,h.tr2_level); end
  % 0.5 um bead: the SSC mode between 10^3 and 10^4.8 with most events (KDE on log)
  x=log10(S(S>0)); e=2:0.02:6.2; c=histcounts(x,e); c=conv(c,ones(1,5)/5,'same');
  ok=e(1:end-1)>2.8 & e(1:end-1)<4.6; [~,j]=max(c.*ok); b05=e(j)+0.01;
  lo=S(S>0 & log10(S)<b05-1);   % well below the 0.5 um bead: noise / debris
  R=[R; table(s,hv,string(h.tr1_par),h.tr1_level,string(t2),numel(S),mean(S<=0),b05,numel(lo),prctile(lo,25),prctile(lo,50),prctile(lo,75),prctile(lo,95),median(W(S<=0)),median(W(S>0&log10(S)<b05-1)), ...
     'VariableNames',{'set','hv','tr1','tr1_level','tr2','n','f_zero','log_b05','n_low','low_p25','low_p50','low_p75','low_p95','W_zero','W_low'})]; %#ok<AGROW>
 end
end
disp(R)
save(fullfile(od, 'ssc_noise_hv_sweep.mat'), 'R')
