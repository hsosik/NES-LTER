function e = fine_bin_edges()
% function e = fine_bin_edges()
% Fine ESD bin edges (micrometres) for Layer A spectra: 24 per decade from
% 0.1 to 1000, plus edges products are likely to use, plus 0 and Inf. Grid
% points within 2% of a required edge are dropped (no sliver bins). Any
% coarse bins whose edges are all in e are exact sums of these bins.

g = round(logspace(-1, 3, 4*24+1), 4, 'significant');
req = [0.5 1:20 22 25 30 35 40 45 50 60 70 80 90 100 150 200 300 500 1000];
near = false(size(g));
for r = req
    near = near | (abs(log(g/r)) < log(1.02) & g ~= r);
end
e = unique([0 g(~near) req Inf]);
end
