function low = euk_local_below(R, line, sz, chl, sig)
% Events whose chl lies below the Euk chl-size reference by more than the cut (step 45, 1 Jan 2027):
% local reference (euk_local) where it has bins: euk_local_ref.cut log below the local median (user
% pick 0.6: an SD-based cut reached 0.9-1.2 log at small sizes, where the Euk spread is wide); else
% the straight line (line = robustfit [a b]) with euksyn_max_chl_below_euk, as before; neither: false
low = false(size(sz));
if ~isempty(R) && ~isempty(R.x)
    x = R.x; y = R.y; q = sz;
    if numel(x) == 1, v = y + R.b_hi * (q - x);
    else, qc = min(max(q, x(1)), x(end)); v = interp1(x, y, qc); end
    lo = q < x(1); hi = q > x(end); v(lo) = y(1) + R.b_lo * (q(lo) - x(1)); v(hi) = y(end) + R.b_hi * (q(hi) - x(end));
    low = chl - v < -sig.euk_local_ref.cut;
elseif ~isempty(line)
    low = chl - (line(1) + line(2) * sz) < -sig.euksyn_max_chl_below_euk;
end
end
