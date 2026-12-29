function q = review_sample(fcsdat, fcshdr, cls, info, old, outdir, fcsname, t, pro_measured, R)
% function q = review_sample(fcsdat, fcshdr, cls, info, old, outdir, fcsname, t, pro_measured, R)
% Review output for one classified sample: writes the frame image to
% outdir/frames/<name>.png (and <name>_noburst.png for a file with a time burst) and returns the QC struct for review_viewer. Meant to be
% called right after assign_class_v2, inside a parfor (process_cruise step 3 or
% review_cruise). old: previous classes for the same events, or [] (production).
%
% Nov 2026, classification review

if nargin < 10 || isempty(R), R = review_config(); end
% PE-triggered run (GL2 trigger edge, no BL3 edge; else 'phyto_PE' in the name): lower chl axis
te = struct(); if isfield(info, 'trigger_edges') && isstruct(info.trigger_edges), te = info.trigger_edges; end
if isempty(fieldnames(te)), pe_run = contains(fcsname, 'phyto_PE'); else, pe_run = isfield(te, 'GL2') && ~isfield(te, 'BL3'); end
if pe_run && isfield(R, 'lim_pe')
    for k = fieldnames(R.lim_pe)', R.lim.(k{1}) = R.lim_pe.(k{1}); end
end
frame = ['frames/' regexprep(fcsname, '\.fcs$', ['.' R.format])];
nrow = review_frame(fcsdat, fcshdr, cls, info, old, fullfile(outdir, frame), R);
q = review_qc(cls, info, old);
q.file = fcsname; q.time = t; q.frame = frame; q.nrow = nrow;
if pe_run && isfield(R, 'lim_pe'), q.lim = R.lim_pe; end % per-file axis limits for the viewer
% time-burst file: a second frame without the burst events (the page's "hide burst
% events" toggle); the classes are the same, burst events are unassigned in both
if isfield(info, 'trace') && isfield(info.trace, 'time_burst') && any(info.trace.time_burst)
    q.frame_nb = ['frames/' regexprep(fcsname, '\.fcs$', ['_noburst.' R.format])];
    review_frame(fcsdat, fcshdr, cls, info, old, fullfile(outdir, q.frame_nb), R, ~info.trace.time_burst(:));
end
% SYBR-corrected preserved run (classifier step 31): the frame's crypto panel shows adjusted
% BL2; a second frame (and its no-burst copy) with the unadjusted positions for the page's
% "unadjusted BL2" toggle. Classes are the same in all frames
if isfield(info, 'sybr_comp') && info.sybr_comp
    Rr = R; Rr.crypto_raw = true;
    q.frame_raw = ['frames/' regexprep(fcsname, '\.fcs$', ['_rawBL2.' R.format])];
    review_frame(fcsdat, fcshdr, cls, info, old, fullfile(outdir, q.frame_raw), Rr);
    if isfield(q, 'frame_nb')
        q.frame_raw_nb = ['frames/' regexprep(fcsname, '\.fcs$', ['_rawBL2_noburst.' R.format])];
        review_frame(fcsdat, fcshdr, cls, info, old, fullfile(outdir, q.frame_raw_nb), Rr, ~info.trace.time_burst(:));
    end
end
if isfield(info, 'sybr_drift'), q.sybr_drift = info.sybr_drift.value; q.sybr_flag = double(info.sybr_drift.flag); end
q.pro_measured = pro_measured;
q.trigger = sprintf('%s %g', fcshdr.tr1_par, fcshdr.tr1_level);
q = add_flow_qc(q, fcsdat, fcshdr);
end
