% Bead SSC spread vs signal level at fixed photon count (Dec 2026 scatter study):
% the BL1-bright bead in bead_hv_experiment2 at SSC 150-270 V. The rise in spread
% at low raw SSC gives the electronic noise (~100-200 raw SD).
% Saves output/pro_scatter/bead_ssc_spread_vs_hv.mat (R).
od = fullfile(fileparts(mfilename('fullpath')), '..', 'output', 'pro_scatter'); if ~exist(od, 'dir'), mkdir(od), end
cd_ = fileparts(fileparts(mfilename('fullpath'))); addpath(cd_, fullfile(cd_, '..'));
D={'//sosiknas1/Lab_data/Attune/ATX_FSC_misc_experiments/bead_hv_experiment2/', 'Bead hv experiment 2 with Kevin_Group_day0_Bead hv experiment 2 %d.fcs'; ...
   '//sosiknas1/Lab_data/Attune/ATX_FSC_misc_experiments/bead_hv_experiment2/FCB_bead_hv_experiment1_with kevin_mira/', 'FCB_Bead hv experiment 2 with Kevin+Mira(1)_Group_day0_Bead hv experiment 2 %d.fcs'};
R=table;
for s=1:2
 for v=150:10:270
  f=[D{s,1} sprintf(D{s,2},v)]; if ~exist(f,'file'), continue, end
  [d,h]=fca_readfcs(f); pn={h.par.name}; g=@(n) double(d(:,strcmp(pn,n)));
  S=g('SSC-H'); A=g('SSC-A'); B=log10(max(g('BL1-H'),1)); hv=h.par(strcmp(pn,'SSC-H')).hv;
  % 0.5 um singlets: BL1 main mode +-0.12, then SSC mode +-0.5
  bm=bead_peak(B(B>3.8 & B<4.6)); k=abs(B-bm)<0.12 & S>0;
  ls=log10(S(k)); sm=bead_peak(ls); k2=abs(ls-sm)<0.5; x=ls(k2);
  la=log10(max(A(k),1)); la=la(k2);
  R=[R; table(s,hv,numel(x),10^sm,1.4826*mad(x,1),std(x),1.4826*mad(la,1),'VariableNames',{'set','hv','n','ssc_mode','rsd','sd','rsdA'})]; %#ok<AGROW>
 end
end
disp(R); save(fullfile(od, 'bead_ssc_spread_vs_hv.mat'), 'R');
