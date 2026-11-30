function [low, ci] = euk_chl_cut(class, F, edge_BL3, sig, has_pe, floor_SSC)
% function [low, ci] = euk_chl_cut(class, F, edge_BL3, sig, has_pe, floor_SSC)
% Per-file Euk chl:size cut (Nov 2026), settings sig.euk_chl. Called by
% assign_class_v2 for live files (sig.euk_chl_in_v2) and by assign_class_discrete for
% preserved runs, after their own Pro steps (classifier review step 6: one copy).
% Faint Syn-sized particles near the chl trigger, with low chl for their size and
% PE:chl between Euk and Syn, can form their own small Euk components (live EN644
% 24Aug2019d Sample(41): 336 such Euks, chl:size 0.42 vs the file's Euks 1.46, about
% 0.3 above the chl edge, no chl gap below them). Reference: the file's clear Euks,
% at least euk_chl.core_above_edge above the BL3 trigger edge (>= core_min_n).
% Euks (class 1) are cut (low) where
%  - chl:size is below the clear Euks' median less below_core (cut no higher than
%    cut_max) and GL2:GL3 below max_GL2GL3, or
%  - BL3 is below the line BL3 = a + ridge_slope*size through the clear Euks by
%    ridge_k robust SDs (small dim particles, EN661 C07N05: size -2 to -1, BL3 near
%    the trigger edge, pass the chl:size cut; small Euks need relatively more chl), or
%  - within pe_edge_win of the chl edge with PE:chl pe_above_core above the clear
%    Euks' (between Euk and Syn; EN644 C02N02, 43 m: 178 small events hand left
%    unassigned)
% With euk_chl.pile_gate (live only), only where the low chl:size no-PE particles pile
% up at the chl trigger (see below); has_pe (PE detected) and floor_SSC (SSC floor) are
% read only then.
% ci: cut, ridge [a b sd], ceiling (pile gate; Inf = no limit, -Inf = no pile),
% pile_peak, pile_ratio, n_lowchl (chl:size test), n_dim (ridge, not chl:size),
% n_highpe (PE:chl, neither of the others)

ec = sig.euk_chl; n = numel(class);
low = false(n, 1);
ci = struct('cut', NaN, 'ridge', NaN(1, 3), 'ceiling', NaN, 'pile_peak', NaN, 'pile_ratio', NaN, ...
    'n_lowchl', 0, 'n_dim', 0, 'n_highpe', 0);
if ~ec.on || ~isfinite(edge_BL3), return, end
core = class == 1 & F.BL3 > edge_BL3 + ec.core_above_edge & isfinite(F.chlSSC);
if sum(core) < ec.core_min_n, return, end
ci.cut = min(ec.cut_max, median(F.chlSSC(core)) - ec.below_core);
low = class == 1 & F.chlSSC < ci.cut & F.GL2GL3 < ec.max_GL2GL3;
ci.n_lowchl = sum(low);
b = ec.ridge_slope; a = median(F.BL3(core) - b * F.size(core));
rsd = max(ec.ridge_min_sd, 1.4826 * mad(F.BL3(core) - (a + b * F.size(core)), 1));
ci.ridge = [a b rsd];
dim = class == 1 & F.BL3 < a + b * F.size - ec.ridge_k * rsd;
ci.n_dim = sum(dim & ~low); low = low | dim;
pc = median(F.PEchl(core));
pe = class == 1 & F.BL3 < edge_BL3 + ec.pe_edge_win & F.PEchl > pc + ec.pe_above_core;
ci.n_highpe = sum(pe & ~low); low = low | pe;
if ~ec.pile_gate, ci.ceiling = Inf; return, end
% only where non-phyto particles pile up at the chl trigger (Nov 2026, live): the
% low chl:size, no-PE particles (Euk or unassigned) must peak in chl within
% pile_win of the BL3 edge, and only those below the first valley above that peak
% are cut. Without a pile (HRS2303 05May2023: a separate low-chl cluster 0.6 above
% the edge, old-class Euks) a per-file cut only splits a wide Euk cluster; above a
% valley (AR82A, EN649: large low-chl:size cells 1-2 above the edge) the cells are
% not part of the pile.
% Detritus by chl:size (below detritus_max_chlSSC) is already non-phyto and well
% apart from the Euks; a cloud of it at the trigger is not a pile of Euk-like
% particles (HRS2303 2May2023(2) Sample(13): large particles at chl:size ~ -1 made
% the "pile", and a separate small-Euk group was cut)
ceil_ = -Inf;
lp = ismember(class, [0 1]) & ~has_pe & F.chlSSC < ci.cut & F.chlSSC > sig.detritus_max_chlSSC & ...
    F.BL3 > edge_BL3 - 0.05 & F.SSC > floor_SSC + 0.1;
lp = lp | low;
x = F.BL3(lp) - edge_BL3;
if numel(x) >= ec.pile_min_n
    [f, g] = ksdensity(x, 'NumPoints', 300, 'Bandwidth', ec.pile_bw);
    [fm, ip] = max(f);
    % pile height over the highest peak further up, as a diagnostic only: classifier
    % review step 4 tried requiring 1.2x (HRS2303 2May2023(2) Sample(13): peaks 0.19
    % and 0.62 above the edge within 3% in height, the small-Euk cluster at 0.62 cut),
    % but real trigger piles stand only 1.0-1.15x above the next peak (EN661
    % 04Feb2021(1) Sample(1), EN644 25Aug2019b Sample(49)) and lost their cut
    lm = [false, f(2:end-1) >= f(1:end-2) & f(2:end-1) >= f(3:end), false];
    other = max([0, f(lm & g > ec.pile_win)]);
    ci.pile_ratio = fm / other;
    if g(ip) <= ec.pile_win
        ceil_ = Inf;
        for j = ip + 1:numel(f) - 1
            if f(j) <= f(j - 1) && f(j) < f(j + 1) && max(f(j + 1:end)) >= ec.pile_valley_rise * f(j)
                ceil_ = g(j); break
            end
        end
    end
    ci.pile_peak = g(ip);
end
ci.ceiling = ceil_;
low = low & F.BL3 - edge_BL3 < ceil_;
end
