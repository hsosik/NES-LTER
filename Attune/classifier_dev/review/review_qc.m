function q = review_qc(cls, info, old)
% function q = review_qc(cls, info, old)
% Per-file QC numbers for the review viewer, from assign_class_v2 output (class,
% info) and, if given, the old classes. All fields are scalars (NaN when not
% found or not applicable) except trig, the trigger edges struct, so a struct array
% of these converts directly to a table or JSON.
%
% Nov 2026, classification review prototype

cls = double(cls(:));
q = struct(); CS = class_scheme(); pc = CS.class.code(CS.class.code ~= 9)'; %phyto class codes (class_scheme, classifier review step 5)
q.n_events = numel(cls);
for k = pc
    q.(sprintf('n%d', k)) = sum(cls == k);
end
q.pro_lower_bound = double(fieldor(info, 'pro_lower_bound', false)); % class 7 in a file without Pro settings: a lower bound
fl = zeros(size(cls)); if isfield(info, 'flag'), fl = double(info.flag(:)); end
for t = 1:5, q.(sprintf('flag%d', t)) = sum(fl == t); end % see review_config flag_names
q.flag10 = sum(fl == 10); % long-pulse Euks (class 1/12 keep their class): chain-forming diatom index, live v2 only
q.long_pulse_ref_median = double(fieldor(info, 'long_pulse_ref_median', NaN)); % file median SSC log10(A/H) of reference Euks (class_labels)
st = zeros(size(cls)); if isfield(info, 'syn_type'), st = double(info.syn_type(:)); end
synb = ismember(cls, CS.syn_classes);
for t = 1:4, q.(sprintf('syn_type%d', t)) = sum(synb & st == t); end
q.syn_untyped = sum(synb & st == 9);
q.syn_untyped_share = q.syn_untyped / max(1, sum(synb));
q.syn_ambiguous = sum(synb & st == 5); % per-file mixture: no type with posterior >= syn_mix.pmin
q.syn_ambiguous_share = q.syn_ambiguous / max(1, sum(synb));
q.syn_mix_method = ''; q.syn_mix_keep = ''; q.syn_mix_mu = nan(1, 4);
if isfield(info, 'syn_mix')
    q.syn_mix_method = info.syn_mix.method; tn = 'ABCD'; q.syn_mix_keep = tn(info.syn_mix.keep);
    if strcmp(info.syn_mix.method, 'mixture'), q.syn_mix_mu = info.syn_mix.mu; end % NaN for dropped types
end
q.n_catchall = fieldor(info, 'n_catchall', NaN);
% catch-all additions by class (classes 1 2 3 4 5 7 8 11; 11 = Syn clump). Shares are of the class's
% final count; the total is mostly Syn in Syn-rich files, so it is not divided by
% the Euk count. Counted from the final classes of the catch-all
% events (info.trace.catchall): later steps, e.g. the per-file Euk chl:size cut, can
% unassign catch-all Euks, which info.catchall_classes (taken at the catch-all step)
% still counts (AR92 15Aug(9) Sample(32): 202 there, 3 left as Euk)
cc = nan(1, 8);
if isfield(info, 'trace') && isfield(info.trace, 'catchall') && numel(info.trace.catchall) == numel(cls)
    ca = info.trace.catchall(:); cc = arrayfun(@(x) sum(ca & cls == x), [1 2 3 4 5 7 8 11]);
elseif isfield(info, 'catchall_classes') && numel(info.catchall_classes) == 7
    cc(1:7) = double(info.catchall_classes(:)'); % classes 1-8 only; Syn clump not counted there
    cc(8) = fieldor(info, 'n_catchall_syn_clump', NaN);
end
if q.n_catchall == 0, cc = zeros(1, 8); end
q.n_catchall_euk = cc(1);
q.n_catchall_syn = cc(2);
q.n_catchall_syn_clump = cc(8);
q.catchall_euk_share = q.n_catchall_euk / max(1, q.n1);
q.catchall_syn_share = q.n_catchall_syn / max(1, q.n2);
q.euk_chl_gap = finite_or_nan(fieldor(info, 'euk_chl_gap', NaN));
q.syn_PE_gap = finite_or_nan(fieldor(info, 'syn_PE_gap', NaN));
q.syn_PE_floor = finite_or_nan(fieldor(info, 'syn_PE_floor', NaN));
% merged chl (assign_class_v2 sig.chl_fill): events with chl from GL4 (no-PE fill plus the class
% 4/5 fill, n_pe), and the BL3 ceiling above which their chl lies (NaN when none was filled); the
% viewer draws the ceiling on chl axes
cf = fieldor(info, 'chl_fill', struct('n', 0, 'ceil', NaN));
q.n_chl_gl4 = cf.n + fieldor(cf, 'n_pe', 0);
q.bl3_ceil = NaN; if q.n_chl_gl4 > 0, q.bl3_ceil = finite_or_nan(cf.ceil); end
% cluster positions of the final classes (bead-relative log units): median size, chl
% (BL3) and PE (GL2), and for Syn the size spread (IQR). The viewer compares them with
% neighbouring files, so an abrupt shift of a cluster (a class taking a different
% population) shows. NaN when the class has too few events for a stable median
q = add_cluster(q, info, cls == 2, 'syn', 50, true);
q = add_cluster(q, info, cls == 1, 'euk', 50, false);
% low-PE and high-PE crypto apart: they sit ~1.5 log apart in PE, so a median over both
% jumps with the dim:bright mix
q = add_cluster(q, info, cls == 3, 'dcry', 20, false);
q = add_cluster(q, info, cls == 4, 'bcry', 20, false);
sr = fieldor(info, 'syn_ref', struct());
for f = {'size' 'BL3' 'PEchl' 'GL2GL3'}
    q.(['syn_ref_' f{1}]) = finite_or_nan(fieldor(sr, f{1}, NaN));
end
q.edge_pile_frac = fieldor(info, 'edge_pile_frac', NaN);
% laser dropout: share of Syn recorded as split blue/green events, (merged pairs +
% unpaired green, flag 7) / (Syn + flag 7) (class_labels; class_meta.dropout_frac_syn)
q.dropout_frac_syn = finite_or_nan(fieldor(info, 'dropout_frac_syn', NaN));
% time burst (assign_class_v2 sig.time_burst): events in burst bins are unassigned and their
% share of run time comes out of the volume (AttuneTable TimeBurst_frac). burst_gate: where
% the bins start, % of acquisition (preserved runs: the time gate; live runs 0)
tb = fieldor(info, 'time_burst', struct());
q.burst_n = fieldor(tb, 'n', NaN);
q.burst_bins = NaN; if isstruct(tb) && isfield(tb, 'bins'), q.burst_bins = numel(tb.bins); end
q.burst_frac_time = fieldor(tb, 'frac_time', NaN);
q.burst_share = q.burst_n / max(1, q.n_events);
q.burst_median = fieldor(tb, 'median', NaN);
q.burst_gate = NaN;
if isstruct(tb) && isfield(tb, 'edges') && numel(tb.edges) > 1 && isfield(tb, 't0')
    q.burst_gate = 100 * (tb.edges(1) - tb.t0) / max(eps, tb.edges(end) - tb.t0);
end
% slow flow (assign_class_v2 sig.slow_flow): bins where particles cross the beams far slower
% than usual; handled as time-burst bins (inside burst_frac_time and burst_n). slow_frac: their
% share of run time; slow_exclude: above sig.slow_flow.exclude_file_above, excluded by default
sf = fieldor(info, 'slow_flow', struct());
q.slow_frac = fieldor(sf, 'frac_time', NaN);
q.slow_n = fieldor(sf, 'n', NaN);
q.slow_bins = NaN; if isstruct(sf) && isfield(sf, 'bins'), q.slow_bins = numel(sf.bins); end
q.slow_AH_max = NaN; if isstruct(sf) && isfield(sf, 'AH') && any(isfinite(sf.AH)), q.slow_AH_max = max(sf.AH); end
q.slow_act = double(fieldor(sf, 'act', true)); % 0: measured only (preserved runs), events keep their classes
q.slow_exclude = double(isfinite(q.slow_frac) && q.slow_frac > fieldor(sf, 'exclude_above', Inf));
% which test flagged the bins (before the guard): slow particles (fluorescent FSC A/H) or the
% SSC pulse fault (SSC A/H above 1.5 in >= 3 adjacent bins); ssc_AH_max: highest bin SSC A/H
q.slow_bins_fl = NaN; if isstruct(sf) && isfield(sf, 'bins_fl'), q.slow_bins_fl = numel(sf.bins_fl); end
q.slow_bins_ssc = NaN; if isstruct(sf) && isfield(sf, 'bins_ssc'), q.slow_bins_ssc = numel(sf.bins_ssc); end
q.ssc_AH_max = NaN; if isstruct(sf) && isfield(sf, 'SSC_AH') && any(isfinite(sf.SSC_AH)), q.ssc_AH_max = max(sf.SSC_AH); end
% event record broken partway (time_break.m): tbreak_frac share of run time lost after the
% break (NaN: no such check, e.g. SYBR runs; the old flow QC then sets the default exclude),
% tbreak_event first event after which times step back, tbreak_exclude more than half lost
tk = fieldor(info, 'time_break', struct());
q.tbreak_frac = NaN; q.tbreak_event = NaN; q.tbreak_exclude = NaN;
if isfield(info, 'slow_flow') || isfield(info, 'time_break') % classifiers with the check (v2, discrete)
    q.tbreak_frac = 0; q.tbreak_exclude = 0;
    if isstruct(tk) && fieldor(tk, 'found', false)
        q.tbreak_frac = tk.lost; q.tbreak_event = tk.event; q.tbreak_exclude = double(tk.exclude);
    end
end
% late start (assign_class_v2 sig.late_start): sample arriving after particle-free fluid.
% late_flag 0 none, 1 cut (events before the cut unassigned, late_frac of run time out of the
% volume, AttuneTable LateStart_frac), 2 late but no plateau (not corrected). late_gate: the
% cut, % of run time on the timing panel's axis (live runs: first to last event, as the bins)
ls = fieldor(info, 'late_start', struct());
q.late_flag = fieldor(ls, 'flag', NaN);
q.late_frac = fieldor(ls, 'frac_time', NaN);
q.late_n = fieldor(ls, 'n', NaN);
q.late_gate = 100 * q.late_frac;
% start transient (assign_class_v2 sig.start_transient): junk at the start of the run, cut as
% time-burst bins (already in burst_frac_time); start_flag 1 cut, 2 start excess without decay
% (not cut: review)
st = fieldor(info, 'start_transient', struct());
q.start_flag = fieldor(st, 'flag', NaN);
q.start_frac = fieldor(st, 'frac_time', NaN);
q.start_n = fieldor(st, 'n', NaN);
q.start_gate = 100 * fieldor(st, 't_end', NaN); % end of the cut, % of run time on the timing panel's axis
q.ncomp = fieldor(info, 'ncomp', NaN);
cs = fieldor(info, 'crypto_split', struct('n', 0, 'accepted', false));
q.crypto_n = fieldor(cs, 'n', 0);
q.crypto_split_accepted = double(fieldor(cs, 'accepted', false));
q.agreement = NaN;
if ~isempty(old)
    o = double(old(:)); o(~ismember(o, pc)) = 0;
    q.agreement = sum(o == cls & o ~= 0) / max(1, sum(o ~= 0 | cls ~= 0));
    for k = pc
        q.(sprintf('old_n%d', k)) = sum(o == k);
    end
end
% Euk chl-size line and the rules drawn on the chl-minus-Euk-line panel
q.euk_line = review_euk_line(info.features, cls);
rl = fieldor(info, 'rules', struct());
q.euksyn_cut = -fieldor(rl, 'euksyn_max_chl_below_euk', NaN);
q.euk_min_size = fieldor(rl, 'euk_min_size', NaN);
q.trig = fieldor(info, 'trigger_edges', struct());
q.pro_AH_max = fieldor(info, 'pro_AH_max', NaN); % Pro wide-pulse cut (chl pulse-shape panel)
% crypto panel (BL2:GL3 vs PE): the Syn reference and the crypto cuts as BL2 - GL3
sb = finite_or_nan(fieldor(info, 'syn_ref_BL2GL3', NaN));
q.crypto_syn_BL2GL3 = sb;
q.crypto_dB_cut_x = sb + finite_or_nan(fieldor(info, 'crypto_dB_cut', NaN));
q.crypto_dB_low_x = sb + finite_or_nan(fieldor(info, 'crypto_dB_low', NaN));
q.crypto_red_x = sb + fieldor(info, 'crypto_ref_offset', 0) + finite_or_nan(fieldor(info, 'crypto_red_cut', NaN));
if isfield(info, 'syn_type_edges'), q.syn_type_edges = info.syn_type_edges(:)'; else, q.syn_type_edges = [NaN NaN NaN]; end
% type A also needs min(BL2, GL2) at least this far above its floor (drawn in the
% GL2 vs BL2 view as the corner GL2 >= floor + a, BL2 >= floor + a below the first edge)
q.syn_typeA_min_above_floor = fieldor(info, 'syn_typeA_min_above_floor', NaN);
q.syn_typeA_dim_slope = fieldor(info, 'syn_typeA_dim_slope', NaN); % dimmer events: A below e1 - slope*(limit - b)
q.floor_BL2 = NaN; q.floor_GL2 = NaN;
if isfield(info, 'floor') && isfield(info.floor, 'BL2'), q.floor_BL2 = info.floor.BL2; end
if isfield(info, 'floor') && isfield(info.floor, 'GL2'), q.floor_GL2 = info.floor.GL2; end
end

function q = add_cluster(q, info, m, nm, nmin, spread)
v = nan(1, 4);
if isfield(info, 'features') && sum(m) >= nmin
    F = info.features;
    v(1:3) = [median(F.size(m), 'omitnan') median(F.BL3(m), 'omitnan') median(F.GL2(m), 'omitnan')];
    v(4) = iqr(F.size(m));
end
q.([nm '_size']) = v(1); q.([nm '_chl']) = v(2); q.([nm '_pe']) = v(3);
if spread, q.([nm '_size_iqr']) = v(4); end
end

function v = fieldor(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); if isnumeric(v) || islogical(v), v = double(v(1)); end, else, v = d; end
end

function v = finite_or_nan(v)
if ~isfinite(v), v = NaN; end
end
