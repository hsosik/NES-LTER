function R = euk_local(sz, chl, ref, sig)
% Local Euk chl-size reference (step 45, 1 Jan 2027; sig.euk_local_ref). Median chl and robust SD (1.4826 MAD) of the
% reference Euks in size bins euk_local_ref.bw wide with at least min_n; empty (R.x = []) where no
% bin has min_n. Beyond the last bin the median is extended with the slope of the last three bin
% medians (at least three bins), else the straight-line slope; below the first bin with the
% straight-line slope. SDs beyond the ends are those of the end bins
R = struct('x', [], 'y', [], 's', [], 'b_lo', 1, 'b_hi', 1);
ref = ref(:) & isfinite(sz(:)) & isfinite(chl(:)); if sum(ref) < 2, return, end
L = sig.euk_local_ref; ed = floor(min(sz(ref)) / L.bw) * L.bw:L.bw:max(sz(ref)) + L.bw;
if numel(ed) < 2, return, end
ce = ed(1:end-1) + L.bw / 2; b = discretize(sz(ref), ed); v = ~isnan(b); ch = chl(ref);
nb = accumarray(b(v), 1, [numel(ce) 1]); md = accumarray(b(v), ch(v), [numel(ce) 1], @median, NaN);
sd = accumarray(b(v), ch(v), [numel(ce) 1], @(q) 1.4826 * mad(q, 1), NaN);
ok = nb >= L.min_n & isfinite(md); if ~any(ok), return, end
R.x = ce(ok); R.x = R.x(:); R.y = md(ok); R.s = sd(ok);
b1 = 1; if sum(ref) >= 50, w = warning('off', 'all'); bb = robustfit(sz(ref), chl(ref)); warning(w); b1 = bb(2); end
R.b_lo = b1; R.b_hi = b1;
if numel(R.x) >= 3, q = polyfit(R.x(end-2:end), R.y(end-2:end), 1); R.b_hi = q(1); end
end
% The straight chl-on-size line runs 0.2-0.4 log low for large Euks (curved relation, small Euks
% dominate the fit): large class-5 cells in class-12-rich water (AR92 18 Aug) fell below it
