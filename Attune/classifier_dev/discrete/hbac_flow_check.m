function info = hbac_flow_check(info, fcsdat, fcshdr, stained, sig)
% function info = hbac_flow_check(info, fcsdat, fcshdr, stained, sig)
% Flow-fault measures for SYBR runs (assign_class_hbac, Dec 2026), on the same grid as the
% other preserved runs (sig.time_burst: n_bins equal-time bins over the time gate, the last
% gate_frac of acquisition time), reported only (sig.slow_flow.act false in discrete_config):
%   slow particles  median BL1 A/H of stained events (SYBR; bacteria FSC sits at the noise
%                   floor, so FSC A/H means nothing here) above sig.slow_flow.sybr_max_AH
%                   (1.5) per bin, at least sig.slow_flow.min_n events
%   SSC pulse fault median SSC A/H of events with SSC-A and SSC-H above ssc_min_raw above
%                   ssc_max_AH in at least ssc_min_run adjacent bins (as assign_class_v2)
% No SYBR run had either (2,522 runs, 24 Dec 2026: stained BL1 A/H 1.01-1.10, SSC A/H
% 99.9th percentile 1.00 per bin); the measures are there so a future fault shows on the
% review page. info.time_burst gets the grid (edges, counts, t0) and frac_time 0: SYBR runs
% have no junk-burst rule; time_break.m adds a record break's lost share to frac_time.
info.time_burst = struct('n', 0, 'bins', [], 'median', NaN, 'frac_time', 0);
info.slow_flow = struct('bins', [], 'frac_time', 0, 'n', 0, 'AH', [], 'SSC_AH', [], 'bins_fl', [], 'bins_ssc', []);
pn = {fcshdr.par.name};
if ~isfield(sig, 'time_burst') || ~any(strcmp(pn, 'Time')), return, end
TB = sig.time_burst; tt = fcsdat(:, find(strcmp(pn, 'Time'), 1));
if isfield(TB, 'gate_frac') && TB.gate_frac < 1
    full = NaN; try, full = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime])); catch, end
    if ~(full > 0), return, end
    be = linspace(full * (1 - TB.gate_frac), full, TB.n_bins + 1); info.time_burst.t0 = 0;
else
    be = linspace(min(tt), max(tt), TB.n_bins + 1); info.time_burst.t0 = be(1);
end
[hc, ~, bi] = histcounts(tt, be);
info.time_burst.median = median(hc); info.time_burst.edges = be; info.time_burst.counts = hc;
if ~isfield(sig, 'slow_flow') || ~sig.slow_flow.on, return, end
SF = sig.slow_flow; nbn = numel(be) - 1;
W = @(c) fcsdat(:, find(strcmp(pn, c), 1));
mAH = nan(1, nbn); s_ = false(1, nbn);
if all(ismember({'BL1-A' 'BL1-H'}, pn)) && isfield(SF, 'sybr_max_AH')
    ah = W('BL1-A') ./ max(W('BL1-H'), 1); ok = stained(:) & bi > 0;
    for i = 1:nbn, e = ok & bi == i; if sum(e) >= SF.min_n, mAH(i) = median(ah(e)); end, end
    s_ = isfinite(mAH) & mAH > SF.sybr_max_AH;
end
mSSC = nan(1, nbn); s2_ = false(1, nbn);
if all(ismember({'SSC-A' 'SSC-H'}, pn)) && isfield(SF, 'ssc_max_AH')
    sa = W('SSC-A'); sh = W('SSC-H'); ok = sa > SF.ssc_min_raw & sh > SF.ssc_min_raw & bi > 0; r = sa ./ max(sh, 1);
    for i = 1:nbn, e = ok & bi == i; if sum(e) >= SF.ssc_min_n, mSSC(i) = median(r(e)); end, end
    v = isfinite(mSSC); h = v & mSSC > SF.ssc_max_AH;
    for i = find(~v) % sparse bins inside a stretch join it
        a = find(v(1:i - 1), 1, 'last'); b = find(v(i + 1:end), 1) + i;
        h(i) = ~isempty(a) && ~isempty(b) && h(a) && h(b);
    end
    x = diff([0 h 0]); r0 = find(x == 1); r1 = find(x == -1) - 1;
    for k = find(r1 - r0 + 1 >= SF.ssc_min_run), s2_(r0(k):r1(k)) = true; end
end
s = s_ | s2_;
for g = 1:SF.guard, s = s | [s(2:end) false] | [false s(1:end - 1)]; end
sb = find(s);
info.slow_flow = struct('bins', sb, 'frac_time', numel(sb) / nbn, 'n', sum(ismember(bi, sb) & bi > 0), 'AH', mAH, ...
    'exclude_above', SF.exclude_file_above, 'act', false, 'SSC_AH', mSSC, 'bins_fl', find(s_), 'bins_ssc', find(s2_)); %AH: stained-event BL1 A/H per bin
end
