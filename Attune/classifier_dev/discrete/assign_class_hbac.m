function [class, info] = assign_class_hbac(fcsdat, fcshdr, ref, cfg)
% function [class, info] = assign_class_hbac(fcsdat, fcshdr, ref, cfg)
% Classify one SYBR-stained bacteria run (hbac_SYBR_SSC, preserved samples).
% Shared class codes: 0 unassigned, 1 Euk, 2 Syn, 7 Pro, 9 heterotrophic bacteria.
% (Pro is 7 here too, so bacteria are heterotrophs only; "bacteria including
% Pro" is 7 + 9 in the table step.)
%
% Bead-normalized features (attune_features, same-day lab beads). SYBR (BL1)
% spills into the chl (BL3) and PE (GL2) channels along fixed lines, so per
% file:
%   chlx = BL3 - BL1, pex = GL2 - BL1, centred on the stained bacteria
%   (median and robust SD of the core: stained, small, above the BL1 edge)
%   chl excess = chlx above the bacteria by more than cfg.hbac.phyto_sd SDs
%   (and at least cfg.hbac.phyto_min), and chl:size (BL3 - SSC) above
%   cfg.hbac.min_chlSSC (Pro-sized: cfg.hbac.min_chlSSC_pro); PE excess likewise for pex
% Then:
%   Syn (2)  PE excess with Syn-like PE:chl (GL2 - BL3 > cfg.hbac.syn_min_PEchl)
%            and chl:size above cfg.hbac.min_chlSSC, or chl excess with that
%            PE:chl; SSC below cfg.hbac.syn_max_SSC (large PE-signal particles
%            with little chl, EN695 C03N06, are not Syn)
%   Euk (1)  chl excess, not Syn, SSC above cfg.hbac.pro_max_SSC, PE:chl at least
%            cfg.hbac.euk_below_sybr below the stained bacteria's (else unassigned)
%   Pro (7)  chl excess, not Syn, SSC at or below cfg.hbac.pro_max_SSC, PE:chl at least
%            cfg.hbac.pro_below_sybr below the stained bacteria's (else not phytoplankton:
%            bacteria if stained)
%   bacteria (9) the rest that is stained (BL1 - SSC > cfg.hbac.stain_min),
%            above the BL1 trigger edge + cfg.hbac.bl1_edge_margin and no larger
%            than cfg.hbac.bact_max_SSC, and on or above the floor cfg.hbac.bact_floor
%   Syn below a clear GL2 valley among the run's Syn, junk-like (cfg.hbac.syn_valley),
%            are unassigned
%   Syn groups on the bacteria's PE tail (cfg.hbac.syn_tail) are not Syn: bacteria
%            if they pass the bacteria rules
%   Syn below a clear BL1 valley with modest PE over the SYBR line (cfg.hbac.syn_bl1valley):
%            bacteria if they pass the bacteria rules
% Hand-gated SYBR runs, 24 runs on 6 cruises (examine_hbac, Nov 2026):
%   bacteria chlx 0.35 +- 0.14, pex -0.52 +- 0.18 in every cruise;
%   BL1 - SSC 1st percentile ~0; SSC 5-95% -2.6 to -1.5
%
% HNA / LNA (hbac_hna_split, cfg.hbac.hna): per-event info.bact_type, uint8,
%   1 LNA, 2 HNA, 0 not bacteria. Cut on y = BL1 - slope * (SSC + 2) at the
%   run's SYBR density valley when it is clear (info.hna.method 'valley'),
%   else a fixed cut ('fixed': HNA and LNA merged, mostly summer surface
%   samples; the split there is nominal).
%
% info - core offsets and SDs, thresholds used, trigger edges, features,
%        bact_type, bact_type_names, hna (cut, slope, method, dip, counts)
%
% Nov 2026, discrete-sample classifier development

h = cfg.hbac;
% time break (time_break.m, Dec 2026): records that go wrong partway through the run (Time
% steps back). Classify the events before the break only; the lost share of the time gate
% goes into time_burst.frac_time (out of the volume). No SYBR run had one by Dec 2026
if isfield(cfg, 'sig') && isfield(cfg.sig, 'time_break') && cfg.sig.time_break.on && ~(isfield(cfg.sig, 'time_break_inner') && cfg.sig.time_break_inner)
    gf_ = 1; if isfield(cfg.sig, 'time_burst') && isfield(cfg.sig.time_burst, 'gate_frac'), gf_ = cfg.sig.time_burst.gate_frac; end
    tbk = time_break('find', fcsdat, fcshdr, cfg.sig.time_break, gf_);
    if tbk.found
        cfg.sig.time_break_inner = true; n_ = size(fcsdat, 1);
        if tbk.keep_n >= 100
            [class, info] = assign_class_hbac(fcsdat(1:tbk.keep_n, :), fcshdr, ref, cfg);
            [~, class, info] = time_break('pad', tbk, class, info, n_);
        else
            class = zeros(n_, 1); info = struct('time_break', tbk, 'bact_type', zeros(n_, 1, 'uint8'));
            info.time_burst = struct('n', n_, 'bins', [], 'median', NaN, 'frac_time', 1);
        end
        return
    end
end
[F, finfo] = attune_features(fcsdat, fcshdr, ref);
n = height(F);
class = zeros(n, 1);
e = struct('BL1', -Inf, 'SSC', -Inf);
trigs = [finfo.trigger finfo.trigger2]; levels = [finfo.trigger_level finfo.trigger2_level];
for t = 1:2
    if ismissing(trigs(t)) || strlength(trigs(t)) == 0, continue, end % single-trigger run (EN655 13 Mar 2021 hbac_SYBR runs)
    ch = char(regexp(trigs(t), '(?<=_)\w+$', 'match', 'once'));
    if isfield(e, ch), e.(ch) = finfo.floor.(ch) + log10(levels(t)) - log10(cfg.floor_raw); end
end
chlx = F.BL3 - F.BL1; pex = F.GL2 - F.BL1; stain = F.BL1 - F.SSC; PEchl = F.GL2 - F.BL3;
core = stain > h.stain_min & F.SSC < h.core_max_SSC & F.BL1 > e.BL1 + h.bl1_edge_margin & isfinite(chlx) & isfinite(pex);
info = struct('n_core', sum(core), 'edges', e, 'features', F);
bcore = core;
if sum(core) < h.min_core
    oc = h.default_chlx; sc = h.default_sd; op = h.default_pex; sp = h.default_sd;
else
    oc = median(chlx(core)); sc = max(1.4826 * mad(chlx(core), 1), h.min_sd);
    op = median(pex(core)); sp = max(1.4826 * mad(pex(core), 1), h.min_sd);
end
cut_c = oc + max(h.phyto_min, h.phyto_sd * sc);
cut_p = op + max(h.phyto_min, h.phyto_sd * sp);
chl_ex = chlx > cut_c; pe_ex = pex > cut_p;
% chl excess must also be real chl for the particle's size: large unstained
% particles have low BL1, so chlx is high without chl (v1: Syn 2.2x, Euk 3.3x hand)
chlSSC = F.BL3 - F.SSC;
chl_ex = chl_ex & (chlSSC > h.min_chlSSC | (F.SSC <= h.pro_max_SSC & chlSSC > h.min_chlSSC_pro));
% Syn colour: PE:chl above syn_min_PEchl and at least syn_above_sybr above the stained
% bacteria's (the SYBR spectrum). Without the second, the bright upper edge of the
% bacteria cloud (PE excess just over its cut, PE:chl 0.2-0.9 above the bacteria's) was
% Syn: EN627 C24N06 881 auto vs 363 hand Syn, 5,062 per mL in the CHL run; hand Syn
% sit ~1.0 above (1st percentile 0.38, 204 runs). PE excess without that colour is not
% phytoplankton, so those events stay in the bacteria
synlike = PEchl > h.syn_min_PEchl & PEchl - (op - oc) > h.syn_above_sybr;
syn = ((pe_ex & chlSSC > h.min_chlSSC) | chl_ex) & synlike & F.SSC < h.syn_max_SSC & (pe_ex | F.SSC > h.pro_max_SSC);
% ... and real chl for their size relative to the run's own Syn: a dim, small streak
% from the Syn cluster toward the bacteria (EN627 C24N06: 297 of 651 auto Syn, chl:size
% median 0.87 vs Syn 1.69) passes the colour cuts. Syn chl:size varies between runs
% (~1.0-1.6), so the cut is the median of the run's clearly Syn-coloured events
% (syn_core_above_sybr) less syn_chlSSC_below_core (204 runs, synchl2: 0.8% of hand Syn
% lost, 53% of the other auto Syn removed). Those events are not phytoplankton
lowchl = false(n, 1); info.syn_chlSSC_cut = NaN;
core = syn & PEchl - (op - oc) > h.syn_core_above_sybr;
if sum(core) >= h.syn_core_min_n
    % capped: in runs with bright Syn the median sits high and the cut took a dimmer Syn
    % group (EN720 C07N02: median 1.99, cut 1.34, 220 hand Syn at chl:size 0.9-1.35)
    info.syn_chlSSC_cut = min(h.syn_chlSSC_cut_max, median(chlSSC(core)) - h.syn_chlSSC_below_core);
    lowchl = synlike & chlSSC < info.syn_chlSSC_cut;
    syn = syn & ~lowchl;
end
% ... and no smaller than syn_min_SSC: with the capped cut, small bacteria-edge events
% with chl:size just over it (EN720 C07N02: 83, SSC median -2.17) passed; hand Syn 1st
% percentile -1.73 (204 runs: 0.1% of hand Syn lost, 42% of the other auto Syn removed)
lowchl = lowchl | (synlike & F.SSC <= h.syn_min_SSC);
% (PE brightness separates Syn from the bacteria edge best within a run, per-run AUC
% median 0.999, but Syn PE differs between runs: a fixed floor GL2 > -1.0 changed the
% held-out sets little and cut real Syn in EN644 C13N13, 0.93 -> 0.81x hand; not used)
syn = syn & ~lowchl;
info.n_syn_lowchl = sum(lowchl);
chl_ex = chl_ex & ~lowchl;
phyto = chl_ex | (pe_ex & synlike & ~lowchl);
% Per-run Syn / bacteria-edge split (replaces the rules above where it can be fitted).
% Dim Syn (PE only just over the SYBR spillover, summer and deep samples) overlap the
% bacteria edge in every fixed measure, so the fixed cuts lost about half of them
% (EN655 C16N14 auto 0.44x hand, the same sample's PE run agrees with the hand count;
% EN720 C15N16 0.54x, EN617 C02N12 0.32x). Within a run PE and chl separate them: fit
% 2-4 groups (BIC) to [PE, chl] of the events with some PE excess over the SYBR line,
% sized like Syn; the groups whose mean PE is above the midpoint of the lowest and
% highest group are Syn, the rest stays bacteria (14 runs: 97% of hand Syn kept, 3.8% of
% the other events there taken in; syngmm, Nov 2026)
info.syn_method = 'rules'; info.syn_gmm = struct('n', 0, 'K', NaN, 'mu', []);
cz = zeros(n, 1);
if h.syn_gmm.on
    zone = pex - op > h.syn_gmm.min_pexr & F.SSC < h.syn_max_SSC & F.SSC > h.syn_min_SSC & isfinite(F.GL2) & isfinite(F.BL3);
    iz = find(zone); info.syn_gmm.n = numel(iz);
    if numel(iz) >= h.syn_gmm.min_n
        X = [F.GL2(iz) F.BL3(iz)];
        rng(1, 'twister');
        fi = iz; if numel(iz) > h.syn_gmm.max_fit, fi = sort(randsample(numel(iz), h.syn_gmm.max_fit)); else, fi = 1:numel(iz); end
        best = []; bic = Inf;
        for K = 2:4
            try
                gk = fitgmdist(X(fi, :), K, 'RegularizationValue', 1e-3, 'Replicates', 3, 'Options', statset('MaxIter', 500));
            catch
                continue
            end
            if gk.BIC < bic, best = gk; bic = gk.BIC; end
        end
        if ~isempty(best)
            mu = best.mu(:, 1); sc_ = find(mu > (min(mu) + max(mu)) / 2);
            % ... and with chl near the brightest-PE group's: particle groups with Syn-like PE
            % but far less chl (EN688 C08N23: groups at GL2 -0.95 / -0.80, BL3 ~ -1.0 against
            % Syn -0.77 / -0.16; 3.7x hand Syn) are not Syn (Dec 2026)
            [~, ib] = max(mu); lowc = sc_(best.mu(sc_, 2) < best.mu(ib, 2) - h.syn_gmm.max_chl_below); sc_ = setdiff(sc_, lowc);
            if max(mu) - min(mu) >= h.syn_gmm.min_d_PE
                [~, ci] = max(posterior(best, X), [], 2);
                cz = zeros(n, 1); cz(iz) = ci;
                gsyn = false(n, 1); gsyn(iz(ismember(ci, sc_))) = true;
                info.syn_gmm.K = best.NumComponents; info.syn_gmm.mu = best.mu;
                % where there is no separate Syn group the fit names the brightest
                % bacteria-edge or PE-particle groups Syn (EN688 C08N23: 5,646 vs 601
                % hand, mostly the MysteryPE gate, chl:size ~0.1): its Syn must also pass
                % the run's chl:size cut and a loose Syn colour; Syn found by the rules
                % above are kept too (EN720 C07N02: a dim Syn group the fit merged with
                % the bacteria edge)
                ccut = info.syn_chlSSC_cut; if ~isfinite(ccut), ccut = h.min_chlSSC; end
                gsyn = gsyn & chlSSC > ccut & PEchl - (op - oc) > h.syn_gmm.min_above_sybr;
                % (rule Syn in those low-chl groups are dropped too)
                gsyn = gsyn | (syn & ~(zone & ismember(cz, lowc)));
                chl_ex = chl_ex & ~(zone & ~gsyn);
                syn = gsyn; phyto = chl_ex | gsyn;
                info.syn_method = 'gmm';
            end
        end
    end
end
% Junk streak under the Syn in GL2: a particle streak just above the bacteria in GL2 vs
% BL3 (PE:chl ~0.5 above the bacteria's, chl:size ~0.8, little stain) can outnumber the
% real Syn, set the run's chl:size cut from itself and pass every Syn rule (AR38 C04N08:
% 1,023 auto vs 89 hand Syn, cut 0.28). Real Syn sit higher in PE (GL2), past a clear
% density valley. Among the run's Syn, find the deepest GL2 valley; the group below it
% is not Syn if the valley is clear and that group has junk-like chl:size and stain and
% at least syn_valley.min_high Syn stay above it (EN617 C02N16: the hand Syn are a big dim
% cloud under ~13 bright events, stain 0.38). Those events are left unassigned
% (Dec 2026; 10 whole cruises, 752 runs: 6,515 events removed in 25 runs, 35 of 1.74
% million hand Syn)
% Syn groups on the bacteria's PE tail: in runs with few or no Syn the fit (or the rules)
% make Syn of the brightest-PE stained events at the top of the bacteria cloud, with chl
% on the bacteria line and PE only ~0.1 above the bacteria's 95th percentile (EN688
% C10N12, 150 m: 735 auto Syn, 9 expected from the PE run; C12N15, C07N21, EN720
% C16N02: 11,781). Per fitted group (all of a run's Syn where there was no fit): median
% PE over the SYBR line (pex - op) below syn_tail.max_pexr and median chl over it
% (chlx - oc) below syn_tail.max_chlxr -> not Syn, left to the bacteria rules (Dec 2026,
% 11 cruises against PE-run Syn: 35 groups, false Syn in low-Syn runs 16,388 -> 7,683
% events, runs within 20% of the PE count 408 -> 409 of 530, 0.05% of hand Syn; real
% dim Syn groups sit at 0.57 / 0.19, EN687 C10N13, EN644 C19N18)
info.n_syn_tail = 0;
if h.syn_tail.on
    tail = false(n, 1);
    for g = unique(cz(syn))'
        m = syn & cz == g;
        mp = median(pex(m) - op); mc = median(chlx(m) - oc);
        if mp < h.syn_tail.max_pexr && mc < h.syn_tail.max_chlxr
            % Dropped whole, except clearly Syn events: EN688 C08N22's real Syn (437 of 557
            % hand Syn, PE over the line ~1.0, stain 0.45, chl:size 1.29) share one group with
            % the PE tail of 330,000 Pro/mL (median 0.45 / 0.08), so the whole group went
            % (165 Syn vs 1,605 in its PE run). Events at least keep_pexr over the line with
            % stain and chl:size at least keep_min_stain / keep_min_chlSSC stay Syn; the
            % stain and chl:size limits keep out the unstained low-chl:size junk the keep
            % alone let back (EN688 C07N01 19 -> 64 Syn vs 5 in its PE run, C04N09, AR39B C13N02)
            tail(m & ~(pex - op >= h.syn_tail.keep_pexr & stain >= h.syn_tail.keep_min_stain ...
                & chlSSC >= h.syn_tail.keep_min_chlSSC)) = true;
        elseif h.syn_tail.part_on && mp < h.syn_tail.part_max_pexr && mc < h.syn_tail.part_max_chlxr
            % Partial: a group mixing real Syn with the PE tail of a huge Pro population
            % (EN688 C12N24, 250,000 Pro/mL: one group of 4,406 auto Syn at median 0.54 /
            % 0.11; 18,800 Syn/mL in its Pro run, 55,000 auto, 21,000 hand) loses only its
            % events below syn_tail.part_drop_pexr; dropping it whole took all its Syn
            % (Dec 2026; C12N24 55,000 -> 17,300 per mL. Groups up to 0.7 took real Syn:
            % EN617 C17N17, group at 0.70, 1.32x -> 0.53x its PE-run count)
            tail(m & pex - op < h.syn_tail.part_drop_pexr) = true;
        end
    end
    syn = syn & ~tail; chl_ex = chl_ex & ~tail; phyto = phyto & ~tail;
    info.n_syn_tail = sum(tail);
end
[drop, info.syn_valley] = hbac_syn_valley(syn, F.GL2, chlSSC, stain, h.syn_valley);
syn = syn & ~drop; chl_ex = chl_ex & ~drop; phyto = phyto | drop;
info.n_syn_valley = sum(drop);
% Junk under a BL1 valley: barely stained particles with Syn pigment (EN688 C12N23: a
% cloud tapering to low BL1 at GL2 - BL1 ~0.7, 5,810 auto Syn, 50 hand) pass every Syn
% rule. Among the run's Syn, the deepest clear valley in BL1 (KDE); the group below it is
% not Syn if its median PE over the SYBR line (pex - op) is below
% syn_bl1valley.max_low_pexr: junk groups 1.1-1.4, while very PE-bright real Syn whose
% stain reads low sit at 2.4-3.0 (AR38, EN627, EN644). Dropped events go to the
% bacteria rules (Dec 2026, 11 cruises against PE-run Syn: runs within 20% 409 -> 415
% of 530, over 1.5x 8 -> 4, 0.18% of hand Syn; C12N23 3,374 Syn vs 3,270 PE run)
[drop, info.syn_bl1valley] = hbac_syn_bl1valley(syn, F.BL1, pex - op, h.syn_bl1valley);
syn = syn & ~drop; chl_ex = chl_ex & ~drop; phyto = phyto & ~drop;
info.n_syn_bl1valley = sum(drop);
% Euks below the SYBR spectrum: unstained particles with BL1 near its floor show chl
% and PE "excess" at the stained bacteria's own PE:chl (op - oc, ~ -0.8); with Syn at
% PE:chl > -0.9 they were split between Syn and Euk (EN715 C18N14: 657 Syn, 571 Euk
% outside the hand gates). Hand Euks sit 0.6-0.9 below that spectrum (204 runs,
% hbac_band_eval3, Nov 2026); between them and Syn the events stay unassigned
euklike = PEchl - (op - oc) < -h.euk_below_sybr;
info.n_sybr_band = sum(chl_ex & ~syn & ~euklike & F.SSC > h.pro_max_SSC);
% Pro have no PE: Pro-sized chl-excess events whose PE:chl is not at least pro_below_sybr below
% the stained bacteria's are not phytoplankton and may be bacteria (classifier review step 3:
% 132 held-out SYBR runs, 9,834 such Pro, 2,178 in the hand bacteria gate, 7,638 none, 2 hand
% Pro; hand Pro sit 0.41-0.85 below)
pro_pe = chl_ex & ~syn & F.SSC <= h.pro_max_SSC & PEchl - (op - oc) > -h.pro_below_sybr;
chl_ex = chl_ex & ~pro_pe; phyto = phyto & ~pro_pe; info.n_pro_pe = sum(pro_pe);
class(syn) = 2;
class(chl_ex & ~syn & euklike & F.SSC > h.pro_max_SSC) = 1;
% Pro take up SYBR: events on the BL1 trigger floor have an inflated BL3 - BL1 (EN727
% C11N14: 102 "Pro" at BL1 0.04 above the edge, SSC -2.4, BL3 -1.0; none in a hand
% gate) and are not Pro (Dec 2026)
info.n_pro_bl1_edge = sum(chl_ex & ~syn & F.SSC <= h.pro_max_SSC & F.BL1 <= e.BL1 + h.pro_min_above_bl1_edge);
class(chl_ex & ~syn & F.SSC <= h.pro_max_SSC & F.BL1 > e.BL1 + h.pro_min_above_bl1_edge) = 7;
% stained Euks: SYBR raises their BL1, so their chl excess over the bacteria line is
% small (hand Euks left unassigned: chlx - oc median 0.46, under the ~0.5 cut; about
% half the hand Euks in EN668 C007N13, EN655 C10N13, AR92 C20N15), but their PE:chl
% sits well below the SYBR spectrum. Larger than bacteria, some chl excess, real chl
% for their size, and PE:chl at least euk_stained_below_sybr below the bacteria's
seuk = class == 0 & ~syn & F.SSC > h.bact_max_SSC & chlx - oc > h.euk_stained_min_chlx & chlSSC > h.min_chlSSC ...
    & PEchl - (op - oc) < -h.euk_stained_below_sybr;
class(seuk) = 1; info.n_stained_euk = sum(seuk);
[class, info.large_pro] = hbac_large_pro(class, F, chlSSC, PEchl - (op - oc), stain, h.lp);
% Stained-rule Euks that look like the Pro / bacteria edge: just past bact_max_SSC the
% stained-Euk rule takes the large end of the stained cloud (EN688 C11N24, C04N20, AR39B
% C11N09: SSC ~ -1.1, BL3 ~ 0, chl:size 1.06-1.12, continuing the Pro column, no hand Euks)
% where the large-Pro rule stays off. Those with BL3 below euk_stained_pro.max_BL3 and
% chl:size below euk_stained_pro.max_chlSSC are unassigned (Dec 2026; CHL-run Euks, 690
% runs: over 1.5x 24 -> 22, 0.09% of hand Euks. At chl:size 1.3 it took the low edge of
% real small-Euk clusters in summer EN687, C13N19 / C13N16 at 1.23-1.26, 0.4% of hand Euks)
spe = class == 1 & seuk & F.BL3 < h.euk_stained_pro.max_BL3 & chlSSC < h.euk_stained_pro.max_chlSSC;
class(spe) = 0; info.n_euk_stained_pro = sum(spe);
% Unstained Euks with little chl for their size are particles: a band just under the Euks
% in BL3 vs SSC (EN661 C01N09: 1,567 auto vs 168 hand Euk) and unstained events off the BL1
% floor whose BL3 - BL1 looks high (EN688 C04N15). Euks with chl:size below
% euk_lowchl.max_chlSSC and stain (BL1 - SSC) below euk_lowchl.max_stain are unassigned (max_chlSSC 1.0 -> 1.2, Dec 2026: EN688 C10N09 166 -> 16 Euks against ~7 in its CHL run; CHL-run Euks, 690 runs: over 1.5x 56 -> 24, under 0.5x 38 -> 47, 0.9% of hand Euks)
% (Dec 2026; 11 cruises, 596 runs with >= 50 hand Euk: within 20% 348 -> 375, above 1.5x
% 79 -> 43; 1.4% of hand Euk lost, mostly the low edge of hand gates in runs already low)
lowe = class == 1 & chlSSC < h.euk_lowchl.max_chlSSC & stain < h.euk_lowchl.max_stain;
class(lowe) = 0; info.n_euk_lowchl = sum(lowe);
% Bacteria floor above the BL1 trigger: noise piles up within ~0.15 of the trigger edge,
% reaching higher at small SSC (a valley at ~0.25-0.35 above the edge at SSC -3), so
% bacteria need BL1 at least bact_floor.base above the edge, plus bact_floor.slope per
% log SSC below bact_floor.knee; the events below stay unassigned (Dec 2026; 10 whole
% cruises, 752 runs: auto/hand bacteria within 5% 387 -> 720 runs, 0.17% of hand
% bacteria lost)
fl = h.bact_floor; floor_y = max(h.bl1_edge_margin, fl.base + fl.slope * max(0, fl.knee - F.SSC));
bact = ~phyto & stain > h.stain_min & F.BL1 > e.BL1 + h.bl1_edge_margin & F.SSC <= h.bact_max_SSC;
info.n_bact_floor = sum(bact & F.BL1 < e.BL1 + floor_y);
bact = bact & F.BL1 >= e.BL1 + floor_y;
class(bact) = 9;
% Pro streaks under the chl-excess cut: the bacteria's BL3 - BL1 spread grows toward the
% BL1 floor (AR39B C06N20: robust SD 0.18 at BL1 -1.7, 0.07 at -0.5), so one cut for the
% core (median + 4 SD) is set by the dim bacteria and can sit above a whole Pro streak
% (AR39B C06N20: Pro at BL1 ~ -1.1, 0.2-0.65 above the core, cut 0.70; 67,000 Pro per mL
% in its Pro run, 8 in the SYBR run). Fit the core's median and robust SD of BL3 - BL1
% against BL1 (0.1 bins, robust lines); Pro-coloured, stained, Pro-sized events off the
% BL1 floor and more than pro_streak.min_z SDs above that line are Pro where they bunch in
% BL1: in 0.05 bins, at least pro_streak.min_frac of the core there and pro_streak.min_bg
% times the run's median fraction, at least pro_streak.min_n in all (AR39B C06N20 and
% EN720 C08N09: 0.03-0.08 in the Pro bins, ~0.0005 elsewhere) (Dec 2026)
info.n_pro_streak = 0;
if h.pro_streak.on && sum(bcore) >= h.min_core
    ed = prctile(F.BL1(bcore), [1 99]); bb = ed(1):0.1:ed(2); xm = []; md = []; sd = [];
    for k = 1:numel(bb) - 1
        m = bcore & F.BL1 > bb(k) & F.BL1 <= bb(k + 1);
        if sum(m) >= 200, xm(end + 1) = mean(bb(k:k + 1)); md(end + 1) = median(chlx(m)); sd(end + 1) = 1.4826 * mad(chlx(m), 1); end %#ok<AGROW>
    end
    if numel(xm) >= 3
        pm = robustfit(xm, md); ps = robustfit(xm, sd); xb = min(max(F.BL1, ed(1)), ed(2));
        z = (chlx - (pm(1) + pm(2) * xb)) ./ max(ps(1) + ps(2) * xb, h.min_sd);
        cand = class == 9 & stain > h.stain_min & F.SSC <= h.pro_max_SSC & F.BL1 > e.BL1 + h.pro_min_above_bl1_edge ...
            & z > h.pro_streak.min_z & PEchl - (op - oc) < -h.pro_below_sybr & chlSSC < h.lp.max_chlSSC;
        hb = floor(min(F.BL1(bcore)) / 0.05) * 0.05:0.05:max(F.BL1(bcore)) + 0.05;
        nc = histcounts(F.BL1(cand), hb); nb = histcounts(F.BL1(bcore), hb);
        ok = nb >= 200; fr = nc ./ max(nb, 1); bg = median(fr(ok));
        sb = ok & fr >= h.pro_streak.min_frac & fr >= h.pro_streak.min_bg * bg;
        [~, ~, bi] = histcounts(F.BL1, hb); st = cand & bi > 0; st(st) = sb(bi(st));
        if sum(st) >= h.pro_streak.min_n, class(st) = 7; info.n_pro_streak = sum(st); end
    end
end
% Pro below the chl-excess cut: the cut (core + max(phyto_min, phyto_sd SDs)) crosses the
% base of the Pro streaks in runs with a wide bacteria core (EN720 C08N09: cut 0.57 above
% the core, Pro streaks reach ~0.3 above it, PE:chl -0.5 to -0.8 against the bacteria's).
% Stained events between pro_ext.min_above_core and the cut, Pro-coloured (PE:chl at
% least pro_below_sybr below the bacteria's) and no larger than bacteria, become Pro when
% most of their nearest Pro / bacteria neighbours in [BL1, BL3, SSC] are Pro. Downward
% only (BL3 below the run's Pro median): in EN655 C07N13 (no Pro; 114,000 Euk per mL in
% its CHL run) 83 wrong Pro at the top of a stained picoeuk cluster below the cut grew
% into 546 hand Euks; with the trigger-floor Pro gone the Pro median sat in that cluster,
% so the extension also needs the large-Pro rule's Pro-like chl:size, below lp.max_chlSSC
% (cluster ~1.9) (Dec 2026)
info.n_pro_ext = 0;
if h.pro_ext.on && sum(class == 7) >= h.pro_ext.min_pro
    band = class == 9 & chlx - oc > h.pro_ext.min_above_core & chlx <= cut_c & PEchl - (op - oc) < -h.pro_below_sybr ...
        & F.BL3 < median(F.BL3(class == 7)) & chlSSC < h.lp.max_chlSSC;
    if any(band)
        lab = (class == 7 | class == 9) & ~band; X = [F.BL1 F.BL3 F.SSC];
        idx = knnsearch(X(lab, :), X(band, :), 'K', h.pro_ext.k); cl = class(lab);
        ib = find(band); ib = ib(mean(cl(idx) == 7, 2) >= h.pro_ext.min_frac);
        class(ib) = 7; info.n_pro_ext = numel(ib);
    end
end
% Small stained picoeuks below bact_max_SSC: hand Euks at SSC -1.6 to -1.2 (summer EN687
% C13N16 / C13N19, EN655 C07N13) have chl over the SYBR line 0.35-0.54, chl:size ~1.65,
% stain ~0.9 and PE:chl ~0.5 below the bacteria's, but fall under the chl-excess cut and
% the size cap, so they ended up bacteria. After the Pro steps, unassigned or bacteria
% events in that SSC range with all of these are Euk (cfg.hbac.picoeuk). The stain limit
% keeps bright large Pro out (stain ~0.45; AR38 C12N15, EN644 C17N07 hand Pro). Dec 2026;
% CHL-run Euks, 690 runs: within 30% 377 -> 408, under 0.5x 50 -> 40, over 1.5x 22 -> 22;
% 53 runs >10% closer, 1 farther; 90% of the added events hand Euks.
pk = h.picoeuk; info.n_picoeuk = 0;
if pk.on
    pe = (class == 0 | class == 9) & ~syn & F.SSC > pk.min_SSC & F.SSC <= h.bact_max_SSC ...
        & chlx - oc > pk.min_chlx & chlSSC > pk.min_chlSSC & stain > pk.min_stain ...
        & PEchl - (op - oc) < -pk.below_sybr & F.BL1 > pk.min_BL1;
    class(pe) = 1; info.n_picoeuk = sum(pe);
end
info.chlx = [oc sc cut_c]; info.pex = [op sp cut_p];
% HNA / LNA subtype of the bacteria (like info.syn_type; class 9 unchanged)
[info.bact_type, info.hna] = hbac_hna_split(F.BL1, F.SSC, class == 9, h.hna);
info.bact_type_names = info.hna.names;
info.counts = struct('syn', sum(class == 2), 'euk', sum(class == 1), 'pro', sum(class == 7), 'bact', sum(class == 9), ...
    'lna', info.hna.n_lna, 'hna', info.hna.n_hna);
% flow faults (hbac_flow_check, Dec 2026): stained-event BL1 pulse shape and SSC pulse
% fault per time bin over the gate, reported on the review page only
if isfield(cfg, 'sig'), info = hbac_flow_check(info, fcsdat, fcshdr, stain > h.stain_min & F.BL1 > e.BL1 + h.bl1_edge_margin, cfg.sig); end
end

function [drop, s] = hbac_syn_valley(syn, GL2, chlSSC, stain, v)
% Deepest valley in the GL2 density of the run's Syn (KDE, bandwidth v.bw); dip = valley
% density / the lower of the highest densities either side. The Syn below the valley are
% dropped if dip < v.max_dip, at least v.min_low below and v.min_high (and v.min_high_frac
% of the number below) above, and the lower
% group's median chl:size < v.max_low_chlSSC and median stain (BL1 - SSC) < v.max_low_stain
drop = false(size(syn));
s = struct('cut', NaN, 'dip', NaN, 'n_low', 0, 'n_high', 0, 'low_chlSSC', NaN, 'low_stain', NaN, 'applied', false);
if ~v.on, return, end
x = GL2(syn); x = x(isfinite(x));
if numel(x) < v.min_n, return, end
g = linspace(min(x) - 0.2, max(x) + 0.2, 300); d = ksdensity(x, g, 'Bandwidth', v.bw);
[~, ip] = findpeaks(d);
if numel(ip) < 2, return, end
best = Inf;
for p = 1:numel(ip) - 1
    [m, iv] = min(d(ip(p):ip(p + 1))); iv = iv + ip(p) - 1;
    dd = m / min(max(d(1:iv)), max(d(iv:end)));
    if dd < best, best = dd; s.cut = g(iv); end
end
s.dip = best;
lo = syn & GL2 < s.cut; s.n_low = sum(lo); s.n_high = sum(syn & GL2 >= s.cut);
if ~any(lo), return, end
s.low_chlSSC = median(chlSSC(lo)); s.low_stain = median(stain(lo));
if s.dip < v.max_dip && s.n_low >= v.min_low && s.n_high >= max(v.min_high, v.min_high_frac * s.n_low) && s.low_chlSSC < v.max_low_chlSSC && s.low_stain < v.max_low_stain
    drop = lo; s.applied = true;
end
end

function [drop, s] = hbac_syn_bl1valley(syn, BL1, pexr, v)
% Valleys in the BL1 density of the run's Syn (KDE, bandwidth v.bw, grid v.grid); dip =
% valley density / the lower of the highest densities either side. Of the valleys with at
% least v.min_low Syn below and v.min_high (and v.min_high_frac of the number below)
% above, the deepest; the Syn below it are dropped if dip < v.max_dip and their median
% PE over the SYBR line is below v.max_low_pexr
drop = false(size(syn));
s = struct('cut', NaN, 'dip', NaN, 'n_low', 0, 'n_high', 0, 'low_pexr', NaN, 'applied', false);
if ~v.on, return, end
x = BL1(syn); x = x(isfinite(x));
if numel(x) < v.min_n, return, end
g = v.grid(1):v.grid(2):v.grid(3); d = ksdensity(x, g, 'Bandwidth', v.bw);
[~, ip] = findpeaks(d);
if numel(ip) < 2, return, end
best = Inf;
for p = 1:numel(ip) - 1
    [m, iv] = min(d(ip(p):ip(p + 1))); iv = iv + ip(p) - 1;
    nl = sum(x < g(iv)); nh = numel(x) - nl;
    if nl < v.min_low || nh < max(v.min_high, v.min_high_frac * nl), continue, end
    dd = m / min(max(d(1:iv)), max(d(iv:end)));
    if dd < best, best = dd; s.cut = g(iv); end
end
if ~isfinite(best), return, end
s.dip = best;
lo = syn & BL1 < s.cut; s.n_low = sum(lo); s.n_high = sum(syn & BL1 >= s.cut);
s.low_pexr = median(pexr(lo));
if s.dip < v.max_dip && s.low_pexr < v.max_low_pexr
    drop = lo; s.applied = true;
end
end

function [class, s] = hbac_large_pro(class, F, chlSSC, dS, stain, g)
% Large deep Pro (SSC -1.3 to -0.9, above pro_max_SSC) are named Euk (EN644 C12N07
% 60 m: 1889 of 1994 extra "Euks" in the hand Pro gate; EN720 C19N03, AR38 C12N15,
% AR39B C10N07 alike). They are dim (BL3 ~ 0.1), have little chl for their size
% (chl:size ~1.2 vs Euks ~1.8) and a Pro-like PE:chl (0.6 below the stained
% bacteria's), but small dim Euks overlap them in every cruise, so no fixed cut
% works, and a per-run group fit (as large_pro in assign_class_discrete) split the
% Pro instead of Pro from Euks in the deep runs and took 140 Euks in AR61B C10N04.
% Rule: the Pro-like "Euks" (BL3 < lp.max_BL3, chl:size < lp.max_chlSSC, PE:chl
% at least lp.min_below_sybr below the bacteria's) become Pro only where they
% dominate: at least lp.min_n of them and lp.min_ratio times the run's other Euks
% (204 held-out and tuning SYBR runs, hbdom2, Nov 2026: on in 9 deep runs, 8415 of
% 11293 hand Pro named Euk recovered, no hand Euks moved), counting only those
% stained (BL1 - SSC above lp.min_stain; Dec 2026). Pro take up SYBR; in runs where
% the candidates are hand Pro their median stain is -0.11 to +0.25, where they are
% outside every hand gate (unstained particles, EN644 C22N14, EN661 C13N06, AT46
% C01N13) -0.60 to -0.84. With that test the ratio is 1.5 (was 2): EN720 C08N09 had
% 2,444 candidates against 1,245 Euks (1.96), two streaks of Pro 0.28 apart in BL1
% (G1 / G2) at 52,000 per mL against 46,000-47,500 hand Pro in its CHL and Pro runs.
% 176 held-out SYBR runs: on in 15 (11 before), the same 11 plus EN720 C08N09,
% C16N03, TN368 C116N12, C10N14; no further hand Euks moved; the same at
% min_stain -0.6 to -0.3. lp.min_n counts all candidates and at least
% lp.min_frac_stained of them must be stained: EN687 C16N02 has 235 candidates
% (176 hand Pro), 194 stained, so a stained count against min_n turned it off.
% Dec 2026, scored against CHL-run Euk and Pro-run counts (11 cruises, 690 runs):
% min_n 200 -> 50 and ratio 1.5 -> 1.0 turn it on in 17 more runs. Deep runs at 2-7x
% their CHL-run Euks come to ~1x, and the Pro they gain match their Pro runs (AR38
% C10N03 152 vs 162 events, EN644 C08N03 131 vs 139); EN688 C12N17 94 -> 39 Euks
% (43 expected). Runs within 30% of the CHL count 362 -> 374, over 1.5x 68 -> 56;
% 0.2% of hand Euks moved, mostly EN644 C09N08 (1.32x -> 0.62x) and EN688 C01N21
% (1.34x -> 0.64x), where small Euks sit among the large Pro
s = struct('accepted', false, 'n', 0, 'n_other_euk', 0, 'n_stained', 0);
cand = class == 1 & F.BL3 < g.max_BL3 & chlSSC < g.max_chlSSC & dS < -g.min_below_sybr;
s.n = sum(cand); s.n_other_euk = sum(class == 1 & ~cand); s.n_stained = sum(cand & stain > g.min_stain);
if s.n < g.min_n || s.n_stained < g.min_ratio * s.n_other_euk || s.n_stained < g.min_frac_stained * s.n, s.n = 0; return, end
% Once on, only the stained candidates are Pro (EN688 C10N19: 633 candidates, a tail of
% 234 toward the BL1 floor, stain median -0.67, none hand Pro, 114 in the hand bacteria
% gate); the unstained ones are left unassigned, not Euk (Dec 2026)
s.n_unstained = 0;
if g.stained_only
    un = cand & stain <= g.min_stain; class(un) = 0; cand = cand & ~un; s.n_unstained = sum(un);
end
class(cand) = 7;
s.accepted = true;
end
