function [junk, si] = syn_junk_basins(class, F, sj, refB, refG, gl3min)
% function [junk, si] = syn_junk_basins(class, F, sj, refB, refG, gl3min)
% Faint particles named Syn, found as a separate group by density and spectrum (Dec 2026).
% The Syn (class 2) are split into density basins in chl (BL3) vs PE (GL2) with
% density_basins (sj.grid, sj.bw, sj.merge, sj.floor). The main Syn basin is the one whose
% peak is nearest the run's Syn reference (refB, refG: syn_ref.BL3, rule_ref.syn_GL2), or
% when that one is off the Syn spectrum the brightest with a Syn-type spectrum (below); not the largest: in AR29 C10 N11
% CHL the junk was 56% of the "Syn". Another basin is junk
% when all of these hold:
%  - at least sj.min_n events, its peak at least sj.min_below below the main peak in both
%    BL3 and GL2 (a dimmer group, not a brighter one)
%  - a valley between them: along the line joining the two peaks (events within sj.strip
%    of it, Gaussian density of SD sj.bw), the lowest density between them is at most
%    sj.max_valley x the dim basin's own peak. A dim tail running continuously down to the
%    trigger (AR92 14Aug2025(3) Sample(18): 0.62) stays Syn
%  - off the Syn PE spectrum: the distance between its median spectrum and the main
%    basin's, in BL2 - GL2 and GL2:GL3 together, at least sj.min_dspec (either direction).
%    GL2:GL3 counts only where the basin's median GL3 is above gl3min (10x above its
%    floor: too dim for the per-event test, but a group median is steady). Separate dim
%    groups with Syn's spectrum stay Syn (AR43 PE C05N24: 3,476 events, 99% hand Syn,
%    +0.09). Until 27 Dec 2026 BL2 - GL2 only, one-sided (above): AR28B 03Apr2018 dim
%    groups at -0.15 to -0.29 BL2 - GL2 and GL2:GL3 0.0 against 0.35 stayed Syn (user call: junk)
% Junk found (live AR34B 24Apr2019b Sample(79) +0.44, 21Apr2019a Sample(26) +0.56, AR28B
% 05Apr2018A Sample(18) +0.27; preserved AR29 C10 N11 +0.34): valleys 0-0.26.
% Every event of a junk basin (sparse edge too) is returned in junk.
% si: on, n, basins (table: x, y, n, valley, dspec, dGL2GL3, dist, junk), main (row of the main basin)

if nargin < 6, gl3min = Inf; end

n = numel(class); junk = false(n, 1);
si = struct('on', true, 'n', 0, 'main', NaN, 'basins', table);
s = find(class(:) == 2 & isfinite(F.BL3) & isfinite(F.GL2) & isfinite(F.BL2));
if numel(s) < sj.min_n || ~isfinite(refB) || ~isfinite(refG), return, end
x = F.BL3(s); y = F.GL2(s); d = F.BL2(s) - F.GL2(s); r3 = F.GL2GL3(s); g3 = F.GL3(s);
p = struct('grid', sj.grid, 'bw', sj.bw, 'merge', sj.merge, 'floor', sj.floor);
[~, B, ball] = density_basins(x, y, p);
if height(B) < 2, return, end
B.n_all = accumarray(ball(ball > 0), 1, [height(B) 1]);
% main basin: the one nearest the reference; when that one's median GL2:GL3 (GL3 above
% gl3min) is not Syn-type (at or below sj.main_min_GL2GL3), the brightest (BL3 + GL2) basin
% of at least sj.min_n events with a Syn-type GL2:GL3 instead (AR28B 03Apr2018 CHL C003N07:
% the reference sat on the junk, 184 events at GL2:GL3 0.0, the 92 real Syn at 0.35 above
% them, 27 Dec 2026). Not the brightest always: in AR92 18Aug2025 ProAlt(7) Euk(11) 11
% stray bright events took it and the 28,692 real Syn were called junk
[~, mb] = min(hypot(B.x - refB, B.y - refG));
if isfield(sj, 'main_min_GL2GL3')
    bg = nan(height(B), 1);
    for k = 1:height(B)
        m = ball == k; if median(g3(m), 'omitnan') > gl3min, bg(k) = median(r3(m), 'omitnan'); end
    end
    if bg(mb) <= sj.main_min_GL2GL3
        ok_ = B.n_all >= sj.min_n & bg > sj.main_min_GL2GL3;
        if any(ok_), c_ = find(ok_); [~, j_] = max(B.x(c_) + B.y(c_)); mb = c_(j_); end
    end
end
dm = median(d(ball == mb)); rm = median(r3(ball == mb), 'omitnan');
B.valley = nan(height(B), 1); B.dspec = nan(height(B), 1); B.dGL2GL3 = nan(height(B), 1); B.dist = nan(height(B), 1); B.junk = false(height(B), 1);
for k = 1:height(B)
    if k == mb, continue, end
    m = ball == k;
    B.dspec(k) = median(d(m)) - dm;
    if median(g3(m), 'omitnan') > gl3min, B.dGL2GL3(k) = median(r3(m), 'omitnan') - rm; end
    dg_ = B.dGL2GL3(k); if ~isfinite(dg_), dg_ = 0; end
    B.dist(k) = hypot(B.dspec(k), dg_);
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
        B.valley(k) <= sj.max_valley && B.dist(k) >= sj.min_dspec;
    if B.junk(k), junk(s(m)) = true; end
end
si.n = sum(junk); si.main = mb; si.basins = B;
end
