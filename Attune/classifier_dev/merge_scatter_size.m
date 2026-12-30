function m = merge_scatter_size(s, g, W)
% function m = merge_scatter_size(s, g, W)
% Size scatter merged from SSC (488 nm) and GL1 (532 nm through OD2), both in
% log10 units of their own 1 um bead peak. SSC below the window, GL1 above it,
% and in between a weight that moves linearly (in log GL1) from SSC at the
% window's bottom to GL1 at its top, so the merged size is continuous at both
% edges.
%
% s, g  log10 SSC and GL1 in 1 um bead units (column vectors; NaN GL1 -> SSC)
% W     window [lo hi] in bead units on GL1 (classifier_config cfg.gl1_merge_bead)
% m     log10 merged size in bead units
%
% Replaces the linear mean of SSC and GL1 inside the window, which jumped by
% about half the GL1 - SSC offset at each edge. Cells read GL1 above SSC by
% 0.02-0.16 log at the window top, more with more chl per cell (pigment
% absorption, Mie work), so the old merge left a gap in Euk size distributions
% at 2x the bead and a bump at 0.5x. Dec 2026, user call: keep the window, blend.
lw = log10(W);
m = s;
hi = g > lw(2);
m(hi) = g(hi);
mid = g > lw(1) & ~hi;
w = (g(mid) - lw(1)) / (lw(2) - lw(1));
m(mid) = (1 - w) .* s(mid) + w .* g(mid);
end
