function q = review_flow_fields(q, info)
% function q = review_flow_fields(q, info)
% Flow-fault and record-break fields of the review QC struct, from classifier info
% (assign_class_v2 / assign_class_discrete slow_flow, hbac_flow_check, time_break.m).
% Shared by review_qc (phytoplankton runs) and review_sample_hbac (SYBR runs).
%
% Dec 2026
% slow flow (assign_class_v2 sig.slow_flow): bins where particles cross the beams far slower
% than usual; handled as time-burst bins (inside burst_frac_time and burst_n). slow_frac: their
% share of run time; slow_exclude: above sig.slow_flow.exclude_file_above, excluded by default
sf = ff_(info, 'slow_flow', struct());
q.slow_frac = ff_(sf, 'frac_time', NaN);
q.slow_n = ff_(sf, 'n', NaN);
q.slow_bins = NaN; if isstruct(sf) && isfield(sf, 'bins'), q.slow_bins = numel(sf.bins); end
q.slow_AH_max = NaN; if isstruct(sf) && isfield(sf, 'AH') && any(isfinite(sf.AH)), q.slow_AH_max = max(sf.AH); end
q.slow_act = double(ff_(sf, 'act', true)); % 0: measured only (preserved runs), events keep their classes
q.slow_exclude = double(isfinite(q.slow_frac) && q.slow_frac > ff_(sf, 'exclude_above', Inf));
% which test flagged the bins (before the guard): slow particles (fluorescent FSC A/H; SYBR runs: stained BL1 A/H) or the
% SSC pulse fault (SSC A/H above 1.5 in >= 3 adjacent bins); ssc_AH_max: highest bin SSC A/H
q.slow_bins_fl = NaN; if isstruct(sf) && isfield(sf, 'bins_fl'), q.slow_bins_fl = numel(sf.bins_fl); end
q.slow_bins_ssc = NaN; if isstruct(sf) && isfield(sf, 'bins_ssc'), q.slow_bins_ssc = numel(sf.bins_ssc); end
q.ssc_AH_max = NaN; if isstruct(sf) && isfield(sf, 'SSC_AH') && any(isfinite(sf.SSC_AH)), q.ssc_AH_max = max(sf.SSC_AH); end
% event record broken partway (time_break.m): tbreak_frac share of run time lost after the
% break (NaN: no such check, class files from before 24 Dec 2026; the old flow QC then sets the default exclude),
% tbreak_event first event after which times step back, tbreak_exclude more than half lost
tk = ff_(info, 'time_break', struct());
q.tbreak_frac = NaN; q.tbreak_event = NaN; q.tbreak_exclude = NaN;
if isfield(info, 'slow_flow') || isfield(info, 'time_break') % classifiers with the check (v2, discrete, hbac)
    q.tbreak_frac = 0; q.tbreak_exclude = 0;
    if isstruct(tk) && ff_(tk, 'found', false)
        q.tbreak_frac = tk.lost; q.tbreak_event = tk.event; q.tbreak_exclude = double(tk.exclude);
    end
end
end

function v = ff_(s, f, d)
if isstruct(s) && isfield(s, f), v = s.(f); else, v = d; end
end
