function [class, s] = pe_noise_basin(class, F, chl_band, gate, P)
% function [class, s] = pe_noise_basin(class, F, chl_band, gate, P)
% PE runs: Syn in the no-chl noise hill under the Syn (preserved wrapper, Dec 2026).
% PE-triggered runs have no chl trigger, so the chl-free particles at the PE trigger form a hill
% at the no-chl band (chl_band) and the bottom of the Syn runs into it. Hand gates stop at the
% dip between them on some cruises (EN617) and run into the hill on others (TN368, EN668,
% EN706); user call 29 Dec 2026: events in the dip are not Syn.
%  1. density basins (density_basins, P.grid, P.bw, P.merge, P.floor) of all events in the
%     time gate (gate) with BL3 below chl_band + P.top, in chl (BL3) vs PE (GL2). The basin
%     boundary follows the hill, which is wider at low PE, rather than one flat chl cut.
%  2. Syn basin: the one with most class-2 events. Noise basins: peak within P.band_tol of
%     chl_band, at least P.min_below under the Syn basin's peak, touching it with a saddle of
%     at most P.max_sad x the lower of the two peaks.
%  3. spectral group test at matched PE: in GL2 bins of P.pe_bin, the GL2:GL3 medians of the
%     group (class-2 events in the noise basins), the other Syn and the noise (non-Syn events
%     within P.noise_dchl of chl_band); per bin (group - Syn) / (noise - Syn) where noise and Syn
%     differ by at least P.min_sep, bins with at least P.bin_min of each; the group-weighted
%     mean (bins covering at least P.min_cover of the group) is the group's position, 0 at the
%     Syn and 1 at the noise. Matching on PE matters: at these levels GL2:GL3 mostly tracks GL3
%     (EN617 C12N20: 0.16 unmatched, 0.62 matched). A group whose spectrum stays with the Syn
%     is kept: a second Syn type under the main Syn (TN368 C100N19, PUB:PEB -0.18 against
%     +0.48, GL2:GL3 Syn-like) or dim Syn running into the hill (EN617 C17N17).
%  4. position at least P.min_pos and at least P.min_n events: the group is unassigned.
% 411 hand-labelled preserved PE runs (cache at 44eb7c4): 9 runs, 4,574 non-hand Syn
% removed, 2,511 hand Syn (hand gates into the dip or hill). EN617 C12N20 1,210, C35N08 605,
% C35N04 484; TN368 C80N23 1,293.
% s: applied, n, rat (saddle ratio), pos (spectral position), n_group
s = struct('applied', false, 'n', 0, 'n_group', 0, 'rat', NaN, 'pos', NaN);
n = numel(class);
if ~isfinite(chl_band) || ~all(ismember({'BL3' 'GL2' 'GL2GL3'}, F.Properties.VariableNames)), return, end
gate = gate(:) & isfinite(F.BL3) & isfinite(F.GL2);
e = find(gate & F.BL3 < chl_band + P.top);
if numel(e) < P.min_events, return, end
[~, B, ball, Sp] = density_basins(F.GL2(e), F.BL3(e), P);
if height(B) < 2, return, end
syn = class(:) == 2;
ns = accumarray(ball(ball > 0), double(syn(e(ball > 0))), [height(B) 1]);
[~, ks] = max(ns);
nz = find(abs(B.y - chl_band) <= P.band_tol & B.y <= B.y(ks) - P.min_below & (1:height(B))' ~= ks);
if isempty(nz), return, end
rat = Sp(nz, ks) ./ min(B.f(nz), B.f(ks)); rat(Sp(nz, ks) == 0) = Inf;
s.rat = min(rat); nz = nz(rat <= P.max_sad);
if isempty(nz), return, end
grp = false(n, 1); grp(e(ismember(ball, nz))) = true; grp = grp & syn;
s.n_group = sum(grp);
if s.n_group < P.min_n, return, end
% spectral position at matched PE
keep = syn & gate & ~grp;
noise = gate & ~syn & F.BL3 < chl_band + P.noise_dchl;
g2 = F.GL2(grp);
be = (floor(min(g2) / P.pe_bin) * P.pe_bin):P.pe_bin:(ceil(max(g2) / P.pe_bin) * P.pe_bin + P.pe_bin);
w = 0; acc = 0;
for b = 1:numel(be) - 1
    in = F.GL2 >= be(b) & F.GL2 < be(b + 1);
    g = grp & in; k = keep & in; z = noise & in;
    if sum(g) < P.bin_min || sum(k) < P.bin_min || sum(z) < P.bin_min, continue, end
    mg = median(F.GL2GL3(g), 'omitnan'); mk = median(F.GL2GL3(k), 'omitnan'); mz = median(F.GL2GL3(z), 'omitnan');
    if mz - mk <= P.min_sep, continue, end
    acc = acc + sum(g) * (mg - mk) / (mz - mk); w = w + sum(g);
end
if w < P.min_cover * s.n_group, return, end
s.pos = acc / w;
if s.pos < P.min_pos, return, end
class(grp) = 0; s.applied = true; s.n = s.n_group;
end
