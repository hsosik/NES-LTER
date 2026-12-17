function [m, info] = st_detect(t, X, has, o)
% Start-of-run transient: cells of X (chl, PE) whose event rate at the start of
% the run is many times the rate over the second half, decaying; events in those
% cells before the decay ends are returned in m.
% t - event times; X - n x 2 (BL3, GL2, log); has - events considered; o - options
if nargin < 4, o = struct(); end
d = struct('win', 0.2, 'w', 0.25, 'ratio', 5, 'min_n', 30, 'bin', 0.02, 'end_ratio', 2, 'max_end', 0.4);
f = fieldnames(d); for k = 1:numel(f), if ~isfield(o, f{k}), o.(f{k}) = d.(f{k}); end, end
n = numel(t); m = false(n, 1); info = struct('n', 0, 'cells', 0, 't_end', 0, 'ratio', NaN, 'capped', false);
tn = (t - min(t)) / max(eps, max(t) - min(t));
ok = has(:) & all(isfinite(X), 2);
if sum(ok) < 100, return, end
ix = floor(X(ok, :) / o.w); ix = ix - min(ix) + 1;
id = sub2ind(max(ix), ix(:, 1), ix(:, 2));
e = tn(ok) < o.win; l = tn(ok) >= 0.5;
ne = accumarray(id, e, [prod(max(ix)) 1]); nl = accumarray(id, l, [prod(max(ix)) 1]);
% smooth over the 3x3 neighbourhood so a blob split across cells is still seen
sz = max(ix); K = ones(3);
ne2 = conv2(reshape(ne, sz), K, 'same'); nl2 = conv2(reshape(nl, sz), K, 'same');
expct = nl2(:) * o.win / 0.5;
fl = ne2(:) >= o.min_n & ne2(:) > o.ratio * max(expct, 1) & ne(:) > 0;
if ~any(fl), return, end
inc = fl(id);
% decay end: first time bin after which the flagged cells' rate stays within end_ratio x plateau
tt = tn(ok); tt = tt(inc);
be = 0:o.bin:1; hc = histcounts(tt, be);
pl = sum(tt >= 0.5) / (0.5 / o.bin); %plateau events per bin
lim = o.end_ratio * max(pl, 1);
above = hc > lim;
k = []; % first bin from which this and the next two bins stay within end_ratio x plateau
for j = 1:numel(hc)
    if all(hc(j:min(end, j + 2)) <= lim), k = j; break, end
end
info.ratio = sum(tt < o.win) / max(1, sum(tt >= 0.5) * o.win / 0.5);
if isempty(k) || be(k) > o.max_end, info.capped = true; return, end %no decay within max_end: a step change, not a transient (flag for review, no cut)
t_end = be(k);
if t_end <= 0, return, end
w = find(ok); w = w(inc);
m(w(tn(w) < t_end)) = true;
info.n = sum(m); info.cells = sum(fl); info.t_end = t_end;
end
