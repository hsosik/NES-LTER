function [low, ci] = euk_low_cloud(class, F, sig, edge_BL3)
% function [low, ci] = euk_low_cloud(class, F, sig, edge_BL3)
% Low-chl clouds among the Euks, by density basins (Dec 2026 dev; replaces the per-file
% Euk chl:size line, euk_chl_cut, when sig.euk_low.on). Reference: the file's clear
% Euks, at least euk_chl.core_above_edge above the BL3 trigger edge (>= core_min_n), as
% for euk_chl_cut: their median chl:size and BL3. The Euks (class 1) are split into
% density basins in size vs chl (density_basins, settings sig.nope). A basin of at least
% euk_low.min_basin_n events is a separate low-chl cloud when its peak's chl:size is more
% than euk_low.below_main below the reference and its peak is below the clear Euks'
% median BL3. Its events (whole basin, sparse edge too) with chl:size more than
% euk_low.event_below_main below the reference are unassigned (flag 5). A low-chl tail
% of the Euk cloud itself is part of the Euks' basin and stays Euk (live AE2426
% 10Nov2024(11) Sample(50): the per-file line removed 132 old-class Euks there).
% Live EN712 12Feb2024(13) Sample(41): separate cloud at chl:size 0.42 below Syn, old
% classes unassigned; EN644 24Aug2019d Sample(41): cloud at 0.34 beside Syn/Pro, more
% events than the clear Euks
el = sig.euk_low; ec = sig.euk_chl; n = numel(class);
low = false(n, 1); ci = struct('ref', NaN, 'n', 0, 'basins', table);
if ~isfinite(edge_BL3), return, end
core = class == 1 & F.BL3 > edge_BL3 + ec.core_above_edge & isfinite(F.chlSSC);
if sum(core) < ec.core_min_n, return, end
ref = median(F.chlSSC(core)); refB = median(F.BL3(core)); ci.ref = ref;
% ... and, wherever they lie, Euks low in both chl:size and GL2:GL3 (euk_chl_cut's
% chl:size test: below the clear Euks' median less euk_chl.below_core, at most
% euk_chl.cut_max, and GL2:GL3 below euk_chl.max_GL2GL3), when euk_low.gl2gl3_test.
% Preserved EN668 C025N05 CHL (10 m, July): ~200 hand-unassigned events below the Euk
% cloud, chl:size 1.18, GL2:GL3 -0.15 (Euks 0.42), in the Euks' own basin
ci.n_gl2gl3 = 0;
if isfield(el, 'gl2gl3_test') && el.gl2gl3_test
    lg = class == 1 & F.chlSSC < min(ec.cut_max, ref - ec.below_core) & F.GL2GL3 < ec.max_GL2GL3;
    low = lg; ci.n_gl2gl3 = sum(lg);
end
ci.n = sum(low);
pool = class == 1 & isfinite(F.size) & isfinite(F.BL3);
ip = find(pool);
if numel(ip) < el.min_n, return, end
[~, B, ball] = density_basins(F.size(ip), F.BL3(ip), sig.nope);
B.n_all = accumarray(ball(ball > 0), 1, [height(B) 1]);
B.pc = B.y - B.x; B.above_edge = B.y - edge_BL3;
B.low = B.n_all >= el.min_basin_n & B.pc < ref - el.below_main & B.y < refB & B.above_edge <= el.max_above_edge;
% ... and not the main body of the Euks (euk_low.max_share, dev Dec 2026): AR77's chl-poor
% Euk branch, 64-69% of the Euks' events, peaks within 0.3 of the trigger edge in some files
% and not in their neighbours, so the whole branch flipped between Euk and unassigned
% (11Oct2023(3) Sample(44): 7,696 cut; Sample(43), (45): none)
B.share = B.n_all / numel(ip);
if isfield(el, 'max_share') && isfinite(el.max_share), B.low = B.low & B.share <= el.max_share; end
for k = find(B.low)'
    m = ip(ball == k); m = m(F.chlSSC(m) < ref - el.event_below_main);
    low(m) = true;
end
ci.n = sum(low); ci.basins = B;
end
