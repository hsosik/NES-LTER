function q = review_sample_hbac(cls, info, cfg, outdir, fcsname, t, fcshdr, R, fcsdat)
% function q = review_sample_hbac(cls, info, cfg, outdir, fcsname, t, fcshdr, R, fcsdat)
% fcsdat (optional): the run's events, for the flow QC (add_flow_qc)
% Review output for one SYBR-stained bacteria run: writes the frame to
% outdir/frames/<name>.png (review_frame_hbac) and returns the QC struct
% (review_qc_hbac) for review_viewer. Called after assign_class_hbac inside the
% process_cruise classify loop (preserved samples).
%
% Nov 2026, preserved-sample review (SYBR runs)

if nargin < 8 || isempty(R), R = review_config_hbac(); end
frame = ['frames/' regexprep(fcsname, '\.fcs$', ['.' R.format])];
nrow = review_frame_hbac(cls, info, fullfile(outdir, frame), R);
q = review_qc_hbac(cls, info, cfg);
q.file = fcsname; q.time = t; q.frame = frame; q.nrow = nrow;
q.pro_measured = 1;
q.trigger = sprintf('%s %g', fcshdr.tr1_par, fcshdr.tr1_level);
if nargin < 9, fcsdat = []; end
q = add_flow_qc(q, fcsdat, fcshdr);
q = review_flow_fields(q, info); % slow flow (stained BL1 A/H), SSC pulse fault, record break: hbac_flow_check, time_break.m
end
