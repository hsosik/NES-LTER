% SSC-H histogram with median SSC-W per bin (Dec 2026 scatter study): bead and
% seawater runs from the 2026 settings evaluation at 220 and 260 V, to see where
% no-pulse (W = 0) heights stop and real pulses start. Prints only.
cd_ = fileparts(fileparts(mfilename('fullpath'))); addpath(cd_, fullfile(cd_, '..'));
B='//sosiknas1/lab_data/Attune/2026_settings_evaluation/';
F={'new_pro_thresh/FCS/underway_settings_alternate_with_new(7)_Group_day0_FCB_bead_check(2).fcs', ...
   'new_pro_thresh/FCS/underway_settings_alternate_with_new(7)_Group_day0_FCB_bead_check(5).fcs', ...
   'new_SSC_hv_260/FCS/underway_settings_alternate_with_new(7)_Group_day0_FCB_bead_check.fcs', ...
   'new_SSC_hv_260/FCS/underway_settings_alternate_with_new(7)_Group_day0_FCB_bead_check(4).fcs', ...
   'underway_original/FCS/underway_settings_alternate_with_new(7)_Group_day0_FCB_bead_check(1).fcs', ...
   'underway_original/FCS/underway_settings_alternate_with_new(6)_Group_day0_Sample(7).fcs'};
ed=[0 1 10 30 100 300 1000 3000 10000];
for i=1:numel(F)
 f=[B F{i}]; if ~exist(f,'file'), fprintf('missing\n'); continue, end
 [d,h]=fca_readfcs(f); pn={h.par.name}; g=@(n) double(d(:,strcmp(pn,n)));
 S=g('SSC-H'); W=g('SSC-W'); hv=h.par(strcmp(pn,'SSC-H')).hv;
 t2=''; if isfield(h,'tr2_par'), t2=sprintf('%s %g',h.tr2_par,h.tr2_level); end
 fprintf('\n%s\n SSC %gV trig %s %g / %s, n %d\n',F{i},hv,h.tr1_par,h.tr1_level,t2,numel(S));
 edh=[ed(2:end) inf]; c=histcounts(S,[ed inf]); w=arrayfun(@(k) median(W(S>=ed(k)&S<edh(k))),1:numel(ed));
 for k=1:numel(ed), fprintf('  SSC-H %6g-%-6g: %5d events, median SSC-W %g\n',ed(k),edh(k),c(k),w(k)); end
end
