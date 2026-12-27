function [junk, si] = syn_junk_basins(class, F, sj, refB, refG)
% function [junk, si] = syn_junk_basins(class, F, sj, refB, refG)
% Faint particles named Syn, found as a separate group by density and spectrum (Dec 2026).
% The Syn (class 2) are split into density basins in chl (BL3) vs PE (GL2) with
% density_basins (sj.grid, sj.bw, sj.merge, sj.floor). The main Syn basin is the one whose
% peak is nearest the run's Syn reference (refB, refG: syn_ref.BL3, rule_ref.syn_GL2), not
% the largest: in AR29 C10 N11 CHL the junk was 56% of the "Syn". Another basin is junk
% when all of these hold:
%  - at least sj.min_n events, its peak at least sj.min_below below the main peak in both
%    BL3 and GL2 (a dimmer group, not a brighter one)
%  - a valley between them: along the line joining the two peaks (events within sj.strip
%    of it, Gaussian density of SD sj.bw), the lowest density between them is at most
%    sj.max_valley x the dim basin's own peak. A dim tail running continuously down to the
%    trigger (AR92 14Aug2025(3) Sample(18): 0.62) stays Syn
%  - off the Syn PE spectrum: its median BL2 - GL2 at least sj.min_dspec above the main
%    basin's. Separate dim groups with Syn's spectrum stay Syn (AR43 PE C05N24: 3,476
%    events, 99% hand Syn, +0.09; AR28B 03Apr2018 PE C003N06/N09: -0.20/-0.16)
% Junk found (live AR34B 24Apr2019b Sample(79) +0.44, 21Apr2019a Sample(26) +0.56, AR28B
% 05Apr2018A Sample(18) +0.27; preserved AR29 C10 N11 +0.34): valleys 0-0.26.
% Every event of a junk basin (sparse edge too) is returned in junk.
% si: on, n, basins (table: x, y, n, valley, dspec, junk), main (row of the main basin)

n = numel(class); junk = false(n, 1);
si = struct('on', true, 'n', 0, 'main', NaN, 'basins', table);
s = find(class(:) == 2 & isfinite(F.BL3) & isfinite(F.GL2) & isfinite(F.BL2));
if numel(s) < sj.min_n || ~isfinite(refB) || ~isfinite(refG), return, end
x = F.BL3(s); y = F.GL2(s); d = F.BL2(s) - F.GL2(s);
p = struct('grid', sj.grid, 'bw', sj.bw, 'merge', sj.merge, 'floor', sj.floor);
[~, B, ball] = density_basins(x, y, p);
if height(B) < 2, return, end
[~, mb] = min(hypot(B.x - refB, B.y - refG));
dm = median(d(ball == mb));
B.n_all = accumarray(ball(ball > 0), 1, [height(B) 1]);
B.valley = nan(height(B), 1); B.dspec = nan(height(B), 1); B.junk = false(height(B), 1);
for k = 1:height(B)
    if k == mb, continue, end
    m = ball == k;
    B.dspec(k) = median(d(m)) - dm;
    u = [B.x(k) - B.x(mb), B.y(k) - B.y(mb)]; L = norm(u);
    if L == 0, continue, end
    u = u / L;
    along = (x - B.x(mb)) * u(1) + (y - B.y(mb)) * u(2);
    across = abs(-(x - B.x(mb)) * u(2) + (y - B.y(mb)) * u(1));
    w = across < sj.strip;
    g = linspace(0, L, 60);
    f = sum(exp(-0.5 * ((g - along(w)) / sj.bw) .^ 2), 1);
    inner = g > 0.1 * L & g < 0.9 * L;
    B.valley(k) = min(f(inner)) / max(f(end), eps);
    B.junk(k) = B.n_all(k) >= sj.min_n && B.x(mb) - B.x(k) >= sj.min_below && B.y(mb) - B.y(k) >= sj.min_below && ...
        B.valley(k) <= sj.max_valley && B.dspec(k) >= sj.min_dspec;
    if B.junk(k), junk(s(m)) = true; end
end
si.n = sum(junk); si.main = mb; si.basins = B;
end
