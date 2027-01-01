function [class, info] = assign_class_discrete(fcsdat, fcshdr, ref, cfg, runtype)
% function [class, info] = assign_class_discrete(fcsdat, fcshdr, ref, cfg, runtype)
% Classify one preserved (discrete) phytoplankton run: assign_class_v2 with the
% preserved-sample settings (discrete_config) and run-type adjustments.
% Class codes are the shared scheme (class_scheme.m): 0 unassigned, 1 Euk, 2 Syn, 3 dim
% crypto, 4 high-PE crypto, 5 Euk with Syn, 6 Euk with PE raised by preservation, 7 Pro,
% 8 Syn on particle, 11 Syn clump (no class 10: dim_euk_class is off for preserved runs).
% Rules by class: CLASSIFIER_RULES.md.
%
% ref     - discrete_bead_reference (same-day lab beads)
% cfg     - discrete_config (cfg.cruise, cfg.gl1_is_od2_scatter set by the caller)
% runtype - 'pro' (phyto_CHL_SSC_pro), 'CHL' (phyto_CHL_SSC) or 'PE' (phyto_PE_SSC);
%           logical true/false is taken as 'pro'/'CHL'
%
% Run-type adjustments:
%  - Pro have their own detritus chl:size cut (cfg.sig.detritus_max_chlSSC_pro, as live):
%    Pro chl:size is 0.27-1.32 (5-95%) in preserved samples, so the preserved cut
%    (0.6) named whole Pro components detritus (EN706 Pro runs: 26,000 hand Pro -> 0).
%    Until classifier review step 3 the Pro cut replaced the cut for every class in Pro runs
%  - CHL runs also assign Pro (cfg.sig.pro_in_chl_runs). Their chl trigger usually
%    cuts off most of the Pro cluster (pro_in_chl_runs: median 5% of a Pro run's
%    Pro recordable), but bright (e.g. deep) Pro can be complete. info.pro
%    reports how close the Pro cluster sits to the chl trigger edge, and
%    info.pro.lower_bound is true where the count is only a lower bound.
%
%  - Large, bright Pro (deep samples; larger than Syn) are named Euk by v2's
%    Pro size rule; a per-file 2-group fit on the small no-PE Euks in
%    [chl:size, GL2:GL3] moves a clearly separate lower group to Pro (large_pro)
%
% info.large_pro - accepted, n moved to Pro, group means, separation
% info.pro - n, peak_above_edge (KDE mode of Pro BL3 minus the chl trigger
%            edge), frac_near_edge (Pro within cfg.sig.pro_edge_band of the edge),
%            lower_bound (false only when the cluster is shown complete: at least
%            cfg.sig.pro_edge_min_n Pro clear of the edge; meaningful for CHL runs only,
%            since dim Pro sit at the edge in Pro runs too); n_lowchl, frac_lowchl
%            (unassigned Pro-like events with chl:size below lp_min_chlSSC, as a
%            fraction of them plus the Pro), uncertain (frac_lowchl above
%            cfg.sig.pro_lowchl_max_frac: Pro not separable from low-chl particles)
%
% Nov 2026, discrete-sample classifier development

if islogical(runtype) || isnumeric(runtype)
    if runtype, runtype = 'pro'; else, runtype = 'CHL'; end
end
runtype = char(runtype);
% time break (time_break.m, Dec 2026): records go wrong partway through the run (Time steps
% back; TN368 preserved, 5 runs). Classify the events before the break only (the time gate
% then loses its share after the break: time_burst.frac_time)
if isfield(cfg.sig, 'time_break') && cfg.sig.time_break.on && ~(isfield(cfg.sig, 'time_break_inner') && cfg.sig.time_break_inner)
    gf_ = 1; if isfield(cfg.sig, 'time_burst') && isfield(cfg.sig.time_burst, 'gate_frac'), gf_ = cfg.sig.time_burst.gate_frac; end
    tbk = time_break('find', fcsdat, fcshdr, cfg.sig.time_break, gf_);
    if tbk.found
        cfg.sig.time_break_inner = true; n_ = size(fcsdat, 1);
        if tbk.keep_n >= 100
            [class, info] = assign_class_discrete(fcsdat(1:tbk.keep_n, :), fcshdr, ref, cfg, runtype);
            [~, class, info] = time_break('pad', tbk, class, info, n_);
        else
            class = zeros(n_, 1); info = struct('time_break', tbk, 'syn_type', zeros(n_, 1, 'uint8'), 'flag', zeros(n_, 1, 'uint8'));
            info.time_burst = struct('n', n_, 'bins', [], 'median', NaN, 'frac_time', 1);
        end
        return
    end
end
% gated, burst-free events only (gate_only, time_drop.m, discrete 2026-12-30g): every fit, density split
% and class decision uses only the events that are counted. The time tests run first, on the whole
% run (assign_class_v2 time_tests_only: junk bursts, slow-flow and no-event bins over the time
% gate); the classifier then runs once on the events inside the time gate (last gate_frac of
% acquisition, process_cruise time_gate) and outside those bins, with the time tests off. Events
% left out are unassigned; the time tests, their share of run time (volume) and the features of
% left-out events come from the whole-run time tests (user call 30 Dec 2026: junk and the
% settling start decide nothing). Hold-out (399 CHL/PE/pro runs, scored in the gate): median
% agreement 0.9498 -> 0.9492, mean +0.0006, 34 better / 26 worse; class totals within 0.1%.
% EN695 CHL C03N06: a sparse trigger-edge smear passes the Pro basin test (102 false Pro;
% basin test fragile on sparse patches, user call 30 Dec 2026)
if isfield(cfg.sig, 'gate_only') && cfg.sig.gate_only && ~(isfield(cfg.sig, 'gate_only_inner') && cfg.sig.gate_only_inner)
    n_ = size(fcsdat, 1); cq = cfg; cq.sig.time_tests_only = true;
    [~, infoq] = assign_class_v2(fcsdat, fcshdr, ref, cq, strcmp(runtype, 'pro') || (strcmp(runtype, 'CHL') && cfg.sig.pro_in_chl_runs));
    keep = true(n_, 1); it_ = find(strcmpi({fcshdr.par.name}, 'Time'), 1);
    if ~isempty(it_) && isfield(cfg.sig.time_burst, 'gate_frac') && cfg.sig.time_burst.gate_frac < 1
        full_ = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime]));
        if full_ > 0, keep = fcsdat(:, it_) <= full_ & fcsdat(:, it_) > full_ * (1 - cfg.sig.time_burst.gate_frac); end
    end
    tq_ = {'time_burst' 'late_start' 'start_transient'};
    for q = 1:numel(tq_), if isfield(infoq.trace, tq_{q}) && numel(infoq.trace.(tq_{q})) == n_, keep = keep & ~infoq.trace.(tq_{q})(:); end, end
    infoq.gate_only = struct('n_kept', sum(keep), 'n_left_out', sum(~keep));
    if sum(keep) < 100 % almost nothing counted: all unassigned
        class = zeros(n_, 1); info = infoq; return
    end
    [class2, info2] = assign_class_discrete(fcsdat(keep, :), fcshdr, ref, time_drop('off', cfg), runtype);
    info = time_drop('merge', infoq, info2, keep);
    class = zeros(n_, size(class2, 2), 'like', class2); class(keep, :) = class2;
    return
end
pro_run = strcmp(runtype, 'pro');
assign_pro = pro_run || (strcmp(runtype, 'CHL') && cfg.sig.pro_in_chl_runs);
if isfield(cfg.sig.split, 'syn_claim_cut_chl') && ~strcmp(runtype, 'CHL'), cfg.sig.split.syn_claim_cut_chl = false; end %near-cut Syn claim with Pro assigned: CHL runs only, not pro runs
[cfg.sig.pe_min_PEchl, info_pe] = euk_af_cut(attune_features(fcsdat, fcshdr, ref), cfg.sig, runtype); %shared with live (euk_af_cut.m)
if isfield(cfg.sig, 'nope') && strcmp(runtype, 'PE'), cfg.sig.nope.no_pro = true; end %no density-basin Pro in PE runs
if ~pro_run && isfield(cfg.sig, 'nope') && isfield(cfg.sig.nope, 'lp_min_peak'), cfg.sig.nope.lp_min_peak = NaN; end %sparse large-Pro route in Pro-setting runs only (TN368 (7) pro C108N14)
cfg.sig.no_pro_runtype =strcmp(runtype, 'PE') && isfield(cfg.sig, 'prolike_off_pe') && cfg.sig.prolike_off_pe; %no Pro-like Euk cut in PE runs (dev Dec 2026)
% catch-all Syn band margin (dev, Dec 2026) in PE runs only: there the low-chl PE events near the
% no-chl band are particles (EN668 C002N17, TN368 15N24(1)); in Pro and CHL runs they are dim Syn
% (EN720 C16N19(1) 336 hand Syn of 349 rejected, EN687 C10N10, EN706 C10N07)
if ~strcmp(runtype, 'PE') && isfield(cfg.sig, 'catchall_syn_min_above_band') && isfield(cfg.sig, 'catchall_syn_band_pe_only') && cfg.sig.catchall_syn_band_pe_only
    cfg.sig = rmfield(cfg.sig, 'catchall_syn_min_above_band');
end
% Syn-size cap for components in PE runs only (syn_comp_size_cap, Dec 2026): in CHL runs it renamed
% Syn-spectrum components that are not crypto (AR99 C02N16: size 1.06, GL2:GL3 0.61, hand crypto
% -0.18; crypto agree 183 -> 100. EN727 preserved(2) C01N08 / C21N02: broad size-0 components, GL2:GL3
% 0.32-0.39, Syn agree -26 / -16)
if ~strcmp(runtype, 'PE') && isfield(cfg.sig, 'syn_comp_size_cap'), cfg.sig.syn_comp_size_cap = false; end
% detritus-component events kept out of the catch-all in CHL runs only (catchall_skip_det_comp,
% dev Dec 2026): helped every CHL run tested (EN655 C10N13 0.965 -> 0.970); in Pro runs it cost
% hand Syn (EN687 C10N10 ~300) and in PE runs it was mixed (EN617 C21N20 0.978 -> 0.969)
if ~strcmp(runtype, 'CHL') && isfield(cfg.sig, 'catchall_skip_det_comp'), cfg.sig.catchall_skip_det_comp = false; end
[class, info] = assign_class_v2(fcsdat, fcshdr, ref, cfg, assign_pro);
% Syn reference on a large component (crypto-type PE) when low-chl detritus dominates the PE fit:
% refit with the detritus (chl:size <= refit_min_chlSSC) left out of the fit, and keep the refit
% only if its Syn reference comes out at Syn size (EN608 01Feb2018(2) C030N09 CHL: Syn ref on the
% crypto cluster, hand Syn 0/74 -> 71/74, Euk 123 -> 1163 of 1168, crypto 2 -> 42 of 173). All 3490
% hand-labelled preserved phyto runs, Dec 2026: fires in 2 (also AR61B C09N06), the rest unchanged.
% A fit screen in every run cost far more (held-out runs: false Syn +27,751)
info.syn_ref_refit = false;
if isfield(cfg.sig.split, 'refit_min_chlSSC') && ~isempty(cfg.sig.split.refit_min_chlSSC) && isfield(info, 'trace') && ...
        isfield(info.trace, 'syn_ref0') && isfield(info.trace.syn_ref0, 'size') && info.trace.syn_ref0.size > cfg.sig.syn_comp_cap_size
    c2 = cfg; c2.sig.split.fit_min_chlSSC = cfg.sig.split.refit_min_chlSSC;
    [class2, info2] = assign_class_v2(fcsdat, fcshdr, ref, c2, assign_pro);
    if isfield(info2, 'trace') && isfield(info2.trace, 'syn_ref0') && isfield(info2.trace.syn_ref0, 'size') && ...
            info2.trace.syn_ref0.size <= cfg.sig.syn_comp_cap_size
        class = class2; info = info2; info.syn_ref_refit = true;
    end
end
% Syn bottom claimed to Pro in CHL runs (claim_keep_syn, Dec 2026): in split mode v2 gives Pro
% the claimed Syn near a Pro basin that are spectrally nearer it (split.claim_pro_spec, PE:chl
% midpoint). In CHL runs the "basin" can be the Syn's own bottom on the chl trigger, and the
% midpoint then falls inside the Syn cluster (EN688 (3) C07N17 CHL: 531 hand Syn to Pro, GL2:GL3
% 0.20 vs Syn 0.35, Syn line continuing down GL2 at the BL3 trigger). Where the claim fired, v2 is
% rerun without it and claimed events it then keeps as Syn are Syn; the others stay Pro (with the
% claim off throughout, 5,952 Pro in 50 CHL runs fell to unassigned, 4,799 hand Pro: EN720 (2)
% C07N06). 918 CHL runs on 12 cruises: 1,235 events to Syn in 5 runs (444 hand Syn, 0 hand Pro)
info.claim_keep_syn = struct('applied', false, 'n', 0);
if strcmp(runtype, 'CHL') && isfield(cfg.sig, 'claim_keep_syn') && cfg.sig.claim_keep_syn && isfield(info, 'split') && ...
        isfield(info.split, 'n_claim_to_pro') && info.split.n_claim_to_pro > 0 && isfield(info.split, 'claim_to_pro')
    c4 = cfg; c4.sig.split.claim_excl_pro_sd = -Inf; if info.syn_ref_refit, c4.sig.split.fit_min_chlSSC = cfg.sig.split.refit_min_chlSSC; end
    class4 = assign_class_v2(fcsdat, fcshdr, ref, c4, assign_pro);
    ic_ = info.split.claim_to_pro(:); ic_ = ic_(class(ic_) == 7 & class4(ic_) == 2);
    class(ic_) = 2; info.claim_keep_syn = struct('applied', ~isempty(ic_), 'n', numel(ic_));
end
info.euk_autofluor = info_pe;
G = []; if isfield(info, 'rule_ref'), G = info.rule_ref; end %class_rules references; this wrapper's routes are marked in it
info.pe_syn_trim = struct('applied', false, 'n', 0, 'gap', -Inf, 'low_peak', NaN, 'offline_resid', NaN, 'offline', false);
if strcmp(runtype, 'PE')
    [class, info.pe_syn_trim] = pe_syn_trim(class, info, cfg);
end
% PE-triggered runs: every recorded event carries some PE, so v2's catch-all counts the
% low-chl particle cloud (no chl trigger; BL3 ~ -1.3) as cell-like and gives it the Syn
% of its neighbours, without the detritus chl:size cut (TN368 15N24(1): 499 catch-all
% "Syn", chl:size median -0.23, PE:chl +0.49, none hand-gated). Catch-all Syn with chl:size
% below pe_catchall_syn_min_chlSSC are unassigned (the 0.6 detritus cut also took real dim
% Syn there: hand-gated Syn chl:size 5th percentile ~0.26)
info.n_pe_catchall_syn_removed = 0;
if strcmp(runtype, 'PE') && isfield(info, 'trace') && isfield(info.trace, 'catchall')
    rm = class == 2 & info.trace.catchall & info.features.chlSSC < cfg.sig.pe_catchall_syn_min_chlSSC;
    class(rm) = 0; info.n_pe_catchall_syn_removed = sum(rm);
end
% PE runs: the low-chl particle cloud as a group of catch-all "Syn" above that cut (classifier
% step 25, Dec 2026; EN617 C17N17, EN720 C16N19, EN668 C021N21). See pe_catchall_group below
info.pe_catchall_group = struct('applied', false, 'n', 0, 'cut_groups', [], 'groups', nan(0, 6));
if strcmp(runtype, 'PE') && isfield(cfg.sig, 'pe_catchall_group') && cfg.sig.pe_catchall_group.on && ...
        isfield(info, 'trace') && isfield(info.trace, 'catchall')
    [class, info.pe_catchall_group] = pe_catchall_group(class, info, cfg.sig.pe_catchall_group);
end
% PE runs: Syn in a crowded strip at the PE trigger (pe_trigger_band, Dec 2026). Recorded events stop at
% the GL2 trigger, so the bottom of the Syn line meets the particle pile there (EN617 C17N17, EN668
% C002N17). Where non-Syn events on the Syn PE:chl line near Syn size outnumber the Syn within
% pe_trigger_band.w of the GL2 trigger by more than pe_trigger_band.ratio, those Syn are unassigned
info.pe_trigger_band = struct('applied', false, 'n', 0, 'n_syn', 0, 'n_other', 0, 'ratio', NaN);
if strcmp(runtype, 'PE') && isfield(cfg.sig, 'pe_trigger_band') && cfg.sig.pe_trigger_band.on && isfield(info.trigger_edges, 'GL2')
    [class, info.pe_trigger_band] = pe_trigger_band(class, info, cfg.sig);
end
% PE runs: Syn in the no-chl noise hill under the Syn (pe_noise_basin, Dec 2026). Density basins in
% chl vs PE over the time gate; Syn in a noise basin at the no-chl band are unassigned when the basin
% is split from the Syn basin and its Syn match the noise, not the Syn, in GL2:GL3 at matched PE
% (EN617 C12N20, C35N08, C35N04; TN368 C80N23). See pe_noise_basin.m
info.pe_noise_basin = struct('applied', false, 'n', 0, 'n_group', 0, 'rat', NaN, 'pos', NaN);
if strcmp(runtype, 'PE') && isfield(cfg.sig, 'pe_noise_basin') && cfg.sig.pe_noise_basin.on && isfield(info, 'chl_band')
    pn_ = {fcshdr.par.name}; it_ = find(strcmp(pn_, 'Time'), 1); gate_ = true(numel(class), 1);
    if ~isempty(it_) && isfield(info, 'time_burst') && isfield(info.time_burst, 'edges') && ~isempty(info.time_burst.edges)
        gate_ = fcsdat(:, it_) >= info.time_burst.edges(1);
    end
    if isfield(info, 'trace') && isfield(info.trace, 'time_burst'), gate_ = gate_ & ~info.trace.time_burst(:); end
    [class, info.pe_noise_basin] = pe_noise_basin(class, info.features, info.chl_band, gate_, cfg.sig.pe_noise_basin);
end
% Syn on particle where the file has few Syn (synpart_cap, dev Dec 2026): class 8 is judged against
% the file's Syn; with few Syn the upper-PE edge of a large particle cloud passes (EN688 (1) C03N01
% CHL, deep: 536 class 8, 22 Syn, all hand none). Held-out runs: class 8 / Syn 0.03 median, 1.7 at
% the 99th percentile. Class 8 is unassigned where it outnumbers Syn by more than synpart_cap.max_ratio
% or the file has fewer than synpart_cap.min_syn Syn
info.synpart_cap = struct('applied', false, 'n', 0);
if isfield(cfg.sig, 'synpart_cap') && cfg.sig.synpart_cap.on
    n8 = sum(class == 8); n2 = sum(class == 2);
    if n8 > 0 && (n2 < cfg.sig.synpart_cap.min_syn || n8 > cfg.sig.synpart_cap.max_ratio * n2)
        class(class == 8) = 0; info.synpart_cap = struct('applied', true, 'n', n8);
    end
end
info.runtype = runtype;
info.large_pro = struct('accepted', false, 'n', 0, 'method', '', 'mu', [], 'sep', NaN, 'ncand', 0, 'lda_n', 0, 'lda_median', NaN, 'lda_frac', NaN, 'n_extended', 0); %(same fields as large_pro returns)
info.pro_swap = struct('applied', false, 'n_to_pro', 0, 'n_to_0', 0);
nope = isfield(cfg.sig, 'nope') && cfg.sig.nope.on; %no-PE density rules (Dec 2026 prototype): v2 finds Pro from density basins, so the component-based Pro steps below are off
if pro_run && ~nope
    [class, info.pro_swap] = pro_component_swap(class, info, cfg);
end
% ... nor when the density rules found a Pro basin (lp_skip_if_basin, dev Dec 2026): the
% file's Pro cluster is known, and in split mode the no-PE "Euks" large_pro works on
% include the trigger-edge noise (AR39B C14N11 pro: its group fit took a 377-event
% hand-none patch at size -2.3, chl -1.3 next to the real Pro basin)
basin_pro = isfield(info, 'nope') && isfield(info.nope, 'pro_basins') && ~isempty(info.nope.pro_basins) && ...
    isfield(cfg.sig, 'lp_skip_if_basin') && cfg.sig.lp_skip_if_basin;
if assign_pro && ~info.pro_swap.applied && ~basin_pro %(the swap has already found the file's Pro cluster)
    if isfield(cfg.sig, 'lp_pool_abs_pe') && cfg.sig.lp_pool_abs_pe
        % the wider no-PE pool (lp_pool_abs_pe) only where the step already finds Pro without it:
        % in a run with no Pro the extra pool events are trigger-floor noise, and the group fit
        % then calls them a Pro group (EN644 C08N10 pro: 104 noise events at chl -1.09 joined the
        % pool; the fit accepted them plus 21 Euks as 127 Pro; cast neighbour N08 has no Pro)
        c0 = cfg; c0.sig.lp_pool_abs_pe = false;
        [class0, lp0] = large_pro(class, info, c0, pro_run);
        if lp0.accepted, [class, info.large_pro] = large_pro(class, info, cfg, pro_run); else, class = class0; info.large_pro = lp0; end
    else
        [class, info.large_pro] = large_pro(class, info, cfg, pro_run);
    end
end
% v2 components named Euk that are large Pro by their mean: v2 can find a deep sample's
% large Pro as one clean component and name it Euk because it is larger than its Pro size
% limit (EN720 C07N02 CHL, 71 m: size -1.09, BL3 0.12, chl:size 1.21, GL2:GL3 -0.01;
% 589 of 683 hand Pro named Euk). large_pro missed it there (group fit sep 2.23 < 2.5; the
% fixed boundary's Pro side median 1.56 < 2). Such a component's Euk events become Pro
% if its mean is on the Pro side of lp_lda by lp_comp_min_score, small (size < Syn +
% lp_size_above_syn), dim (BL3 < lp_max_BL3) and with chl:size >= lp_comp_min_chlSSC (deep
% Pro comps 1.21-1.24; low-chl debris comps on the Pro side, 0.71-0.81, took 30-370 events
% in surface CHL runs without hand Pro, e.g. EN661 C07N05, EN668 C014N03) and a mixture
% weight >= lp_comp_min_weight (deep Pro comps 0.11, 0.46; small comps of half hand Euks,
% half unassigned, 0.024-0.051, in surface CHL runs: AR92 C01N02, MVCO MV418N01, EN668 C001N01)
info.n_pro_comp_euk = 0; info.pro_comp_sib = [];
if assign_pro && ~nope && ~info.pro_swap.applied && ~info.large_pro.accepted && isfinite(cfg.sig.lp_comp_min_score) ...
        && isfield(info, 'gmm') && ~isempty(info.gmm) && isfield(info, 'comp') && istable(info.comp) && isfield(info.trace, 'has_chl')
    F = info.features; mu = info.comp;
    syn_size = wrapper_syn_size(info, cfg.sig);
    scm = cfg.sig.lp_lda(1) * mu.chlSSC + cfg.sig.lp_lda(2) * mu.GL2GL3 + cfg.sig.lp_lda(3);
    pc = find(mu.label == 1 & scm > cfg.sig.lp_comp_min_score & mu.SSC < syn_size + cfg.sig.lp_size_above_syn ...
        & mu.BL3 < cfg.sig.lp_max_BL3 & mu.chlSSC >= cfg.sig.lp_comp_min_chlSSC & mu.weight >= cfg.sig.lp_comp_min_weight);
    % v2 can split a deep Pro cluster into two components that differ only in GL2:GL3
    % (HB1907 C04N02 CHL, 60 m: GL2:GL3 -0.10 and +0.18, size/BL3/PE:chl within 0.08; the
    % +0.18 one is on the Euk side of lp_lda, 530 hand Pro). Euk components whose mean is
    % within lp_comp_sib_tol of a converted one in size, BL3 and PE:chl, with chl:size >=
    % lp_comp_min_chlSSC, are converted with it
    if ~isempty(pc) && isfinite(cfg.sig.lp_comp_sib_tol)
        t = cfg.sig.lp_comp_sib_tol; sib = false(height(mu), 1);
        for k = pc(:)'
            sib = sib | (abs(mu.SSC - mu.SSC(k)) < t & abs(mu.BL3 - mu.BL3(k)) < t & abs(mu.PEchl - mu.PEchl(k)) < t);
        end
        sib = find(sib & mu.label == 1 & mu.chlSSC >= cfg.sig.lp_comp_min_chlSSC);
        info.pro_comp_sib = setdiff(sib(:)', pc(:)'); pc = union(pc(:)', sib(:)');
    end
    if ~isempty(pc)
        hc = info.trace.has_chl; ci = zeros(size(class));
        ci(hc) = cluster(info.gmm, [F.size(hc) F.BL3(hc) F.PEchl(hc) F.GL2GL3(hc)]);
        m = class == 1;
        % with them their small end, which v2 unassigned as Pro-like Euk (euk_prolike) before
        % this step: HB1907 C04N02 CHL (60 m), ~480 hand Pro smaller than the Syn peak left
        % at 0, or restored to Euk below (Nov 2026)
        if cfg.sig.lp_comp_take_prolike && all(isfield(info.trace, {'euk_prolike' 'after_syncheck'}))
            m = m | (class == 0 & info.trace.euk_prolike & info.trace.after_syncheck == 1);
        end
        m = m & ismember(ci, pc);
        class(m) = 7; info.n_pro_comp_euk = sum(m); info.pro_comp_euk = pc(:)';
    end
end
% the same sibling rule after large_pro: large_pro decides event by event on lp_lda, so a
% component split off a deep Pro cluster by higher GL2:GL3 stays Euk (AR39B C12N07(1) CHL,
% 77 m: component GL2:GL3 +0.38 vs +0.04, size/BL3/PE:chl within 0.1 of the main Pro
% component, chl:size 1.20 vs run Euks 2.06; 314 of 5,195 hand Pro named Euk). Euk
% components within lp_comp_sib_tol of a component that is mostly Pro after large_pro,
% small, dim and with chl:size >= lp_comp_min_chlSSC, become Pro (Nov 2026)
info.n_pro_sib_after_lp = 0; info.pro_sib_after_lp = [];
if info.large_pro.accepted && ~nope && cfg.sig.lp_sib_after_large && isfinite(cfg.sig.lp_comp_sib_tol) ...
        && isfield(info, 'gmm') && ~isempty(info.gmm) && isfield(info, 'comp') && istable(info.comp) && isfield(info.trace, 'has_chl')
    F = info.features; mu = info.comp; t = cfg.sig.lp_comp_sib_tol;
    syn_size = wrapper_syn_size(info, cfg.sig);
    hc = info.trace.has_chl; ci = zeros(size(class));
    ci(hc) = cluster(info.gmm, [F.size(hc) F.BL3(hc) F.PEchl(hc) F.GL2GL3(hc)]);
    np = accumarray(ci(hc), class(hc) == 7, [height(mu) 1]); nn = accumarray(ci(hc), 1, [height(mu) 1]);
    pk = find(np >= 100 & np > 0.5 * nn); sib = false(height(mu), 1);
    for k = pk(:)'
        sib = sib | (abs(mu.SSC - mu.SSC(k)) < t & abs(mu.BL3 - mu.BL3(k)) < t & abs(mu.PEchl - mu.PEchl(k)) < t);
    end
    sib(pk) = false;
    sib = find(sib & mu.label == 1 & mu.chlSSC >= cfg.sig.lp_comp_min_chlSSC & mu.SSC < syn_size + cfg.sig.lp_size_above_syn & mu.BL3 < cfg.sig.lp_max_BL3);
    if ~isempty(sib)
        m = class == 1 & ismember(ci, sib);
        class(m) = 7; info.n_pro_sib_after_lp = sum(m); info.pro_sib_after_lp = sib(:)';
    end
end
% small Euks v2 unassigned as Pro-like (euk_prolike: no PE, smaller than the Syn peak,
% chl below pro_max_BL3, which discrete_config raises to 0.3 for CHL-run Pro) go back
% to Euk where their spectrum is Euk-like: on the Euk side of the Pro-vs-Euk boundary
% (lp_lda) in [chl:size, GL2:GL3]. EN655 C10N16 CHL: 1,330 of 5,325 Syn-sized hand Euks
% (GL2:GL3 ~ +0.1; EN655 Pro ~ -0.2 to -0.6) were cut; user: keep that cluster as Euk.
% CHL runs only: there median agreement rose (unseen cruises 0.939 -> 0.947) with Pro
% unchanged; in Pro runs it only added Euk to runs that already overcount them
info.n_euk_prolike_restored = 0;
if strcmp(runtype, 'CHL') && isfield(info, 'trace') && isfield(info.trace, 'euk_prolike') && isfield(info.trace, 'after_syncheck')
    F = info.features;
    pl = class == 0 & info.trace.euk_prolike & info.trace.after_syncheck == 1 & isfinite(F.GL2GL3) & isfinite(F.chlSSC);
    sc = cfg.sig.lp_lda(1) * F.chlSSC + cfg.sig.lp_lda(2) * F.GL2GL3 + cfg.sig.lp_lda(3);
    back = pl & sc < -cfg.sig.euk_restore_margin;
    class(back) = 1; info.n_euk_prolike_restored = sum(back);
    if ~isempty(G), G.euk_prolike(back) = false; end %Euk-side spectrum: not Pro-like (the other Euk rules still apply)
end
% Euks need chl for their size relative to the run's own Euks: faint particles near the
% chl trigger with low chl:size were Euk (EN661 C07N05 CHL, 180 m: 498 auto vs 185 hand
% Euk, chl:size ~0.95 vs Euks 1.77). Cut = median chl:size of the run's clear Euks (chl
% at least euk_chl.core_above_edge above the BL3 trigger edge, >= euk_chl.core_min_n of
% them) less euk_chl.below_core, no higher than euk_chl.cut_max. Euks below it AND with
% GL2:GL3 below euk_chl.max_GL2GL3 are unassigned: the particles have low GL2:GL3, while
% dim real Euks at the low-chl edge of a continuous cloud (EN655 C16N14, TN368 C80N23)
% keep their cloud's GL2:GL3
% low-PE cryptophytes named Syn: v2 names components by PE spectrum only (GL2:GL3 above
% syn_min_GL2GL3 = Syn), and weak crypto PE reads near the Euks' chl spillover spectrum,
% so a low-PE crypto cluster can be named Syn. The Syn check rejects it, and v2's re-check
% then splits it event by event at PE:chl = Euk + euksyn_min_PEchl_above_euk (EN727
% C20N02 CHL: one component, size 0.78, BL3 2.25, PE:chl -1.40, GL2:GL3 0.60; 177 to
% class 5, 683 to Euk; user: low-PE crypto). A Syn-named component that the Syn check mostly
% rejected becomes crypto (3) as a whole when it is much larger than Syn, its PE:chl is
% between the clear Euks' and Syn's, and its chl:size is Euk-like (Nov 2026). Where its
% PE spectrum is not crypto-type it is v2's class 6 population instead (see below)
info.n_crypto_from_syn = 0; info.crypto_from_syn = [];
dc = cfg.sig.lowpe_crypto;
if dc.on && isfield(info, 'gmm') && ~isempty(info.gmm) && isfield(info, 'comp') && istable(info.comp) ...
        && all(isfield(info.trace, {'has_chl' 'after_gmm' 'after_syncheck'})) && isfield(info.trigger_edges, 'BL3') && sum(class == 2) >= cfg.sig.wrapper_min_syn_n
    F = info.features; mu = info.comp;
    core = class == 1 & F.BL3 > info.trigger_edges.BL3 + cfg.sig.euk_chl.core_above_edge & isfinite(F.chlSSC);
    if sum(core) >= cfg.sig.euk_chl.core_min_n
        pc = median(F.PEchl(core)); cc = median(F.chlSSC(core));
        syn_size = wrapper_syn_size(info, cfg.sig); syn_pe = median(F.PEchl(class == 2));
        hc = info.trace.has_chl; ci = zeros(size(class));
        ci(hc) = cluster(info.gmm, [F.size(hc) F.BL3(hc) F.PEchl(hc) F.GL2GL3(hc)]);
        rej = info.trace.after_gmm == 2 & info.trace.after_syncheck == 0;
        nr = accumarray(ci(hc), rej(hc), [height(mu) 1]); nn = accumarray(ci(hc), 1, [height(mu) 1]);
        % a tight cluster, not a broad catch-all component: spread of the rejected events in
        % size and PE:chl (EN727 C20N02 0.18 / 0.16; catch-alls that also passed the other
        % tests, AR61B pro_C32N10, MV337N04, TN368 C02N12, EN687 C05N08: 0.53-0.79)
        sdS = zeros(height(mu), 1); sdP = sdS; hr = hc & rej;
        if any(hr)
            sdS = accumarray(ci(hr), F.size(hr), [height(mu) 1], @std, Inf); sdP = accumarray(ci(hr), F.PEchl(hr), [height(mu) 1], @std, Inf);
        end
        k = find(mu.label == 2 & nr >= dc.min_n & nr >= dc.min_rejected_frac * nn & mu.SSC > syn_size + dc.size_above_syn ...
            & mu.PEchl > pc + dc.PEchl_above_euk & mu.PEchl < syn_pe - dc.PEchl_below_syn & mu.chlSSC > cc - dc.chlSSC_below_euk ...
            & sdS < dc.max_sd_size & sdP < dc.max_sd_PEchl);
        if ~isempty(k)
            m = ismember(ci, k) & rej & ismember(class, [1 5]);
            % class 6 (PE euk cluster) where the group's PE spectrum is not crypto-type:
            % BL2:GL3 at or above v2's crypto cut relative to Syn and GL2:GL3 well above
            % Syn. EN727 C20N02: the 860 events are the same population as v2's class 6
            % there (size 0.75 / 0.80, GL2:GL3 0.60 / 0.61, dB +0.05 / +0.03; the run's
            % cryptos dB -0.7 to -0.8), split from it only by v2's PE:chl re-check cut.
            % Class 6 is Euks with PE channels raised by preservation (counted as Euk)
            to = 3; pcl = cfg.sig.peeuk_cluster; syn = class == 2;
            if pcl.on && isfield(info, 'crypto_dB_cut') && isfinite(info.crypto_dB_cut)
                dBm = median(F.BL2(m) - F.GL3(m)) - median(F.BL2(syn) - F.GL3(syn));
                dGm = median(F.GL2GL3(m)) - median(F.GL2GL3(syn));
                if dBm >= info.crypto_dB_cut && dGm >= pcl.min_dGL2GL3_syn, to = pcl.class; end
            end
            class(m) = to; info.n_crypto_from_syn = sum(m); info.crypto_from_syn = k(:)'; info.crypto_from_syn_class = to;
            if ~isempty(G), G.pe_euk(m) = true; G.crypto_spec(m) = true; end %crypto by the component as a whole
        end
    end
end
% crypto in a crypto-named component dropped by v2's event-level PE test: PE must be
% peeuk_spill_sd robust SDs above the large Euks' PE:chl-vs-chl trend, and a second,
% mid-PE:chl Euk group widens that SD (EN649 C21N18 CHL, 3 m: spill SD 0.38; a clean
% crypto component, 61 events, 53 hand PE euk, GL2:GL3 -0.20, PE:chl -0.71, sat ~2.3 SD
% above the trend; 52 went to 0 and the catch-all put 46 back as Euk). Events v2 had
% as crypto before that test keep it when their spectrum is crypto-type, they are
% clearly larger than Syn and their PE:chl is well above the clear Euks' (Nov 2026)
info.n_crypto_kept = 0;
ck = cfg.sig.cryptokeep;
if ck.on && all(isfield(info.trace, {'after_pro_pe'})) && isfield(info.trigger_edges, 'BL3') && sum(class == 2) >= cfg.sig.wrapper_min_syn_n
    F = info.features;
    core = class == 1 & F.BL3 > info.trigger_edges.BL3 + cfg.sig.euk_chl.core_above_edge & isfinite(F.chlSSC);
    if sum(core) >= cfg.sig.euk_chl.core_min_n
        syn_size = wrapper_syn_size(info, cfg.sig);
        % (only events now unassigned or Euk: classifier review step 3; it overwrote Syn, Pro,
        % Syn on particle, class 10 and Syn clumps before)
        m = info.trace.after_pro_pe == 3 & ismember(class, [0 1]) & F.GL2GL3 < cfg.sig.peeuk_max_GL2GL3 ...
            & F.size > syn_size + cfg.sig.peeuk_size_above_syn & F.PEchl > median(F.PEchl(core)) + ck.PEchl_above_euk ...
            & F.chlSSC > cfg.sig.detritus_max_chlSSC;
        % low-PE (3) or high-PE (4) by PE, as v2's fallback split: high-PE above crypto_min_PE_above_syn
        % (log10 Syn equivalents of PE over the run's Syn; it always gave 3 before step 3).
        % GL2-saturated ones are bright, as in v2's split, and PE is BL2-estimated where GL2
        % saturates: from raw GL2 they read as a few Syns' PE and went dim (AR99 C03N01:
        % 95 events in the hand HighP_Euk gate, GL2 at its maximum)
        pes = F.GL2 - median(F.GL2(class == 2)); sat2 = false(size(m));
        if ~isempty(G) && isfield(G, 'pe_est'), pes = G.pe_est - median(F.GL2(class == 2)); sat2 = G.satG2; end
        class(m) = 3; class(m & (pes > cfg.sig.crypto_min_PE_above_syn | sat2)) = 4; info.n_crypto_kept = sum(m);
        if ~isempty(G), G.pe_euk(m) = true; end %kept although they failed the PE-euk PE test (the other crypto rules still apply)
    end
end
% per-run Euk chl:size cut (euk_chl_cut, the same as v2's live copy; no pile gate here:
% discrete_config sets euk_chl.pile_gate false). Unassigned (flag 5)
info.euk_chl_cut = NaN; info.n_euk_lowchl = 0; info.n_euk_dim = 0; info.n_euk_highpe = 0; info.euk_ridge = NaN(1, 3);
if isfield(info.trigger_edges, 'BL3')
    F = info.features;
    [low, ci] = euk_chl_cut(class, F, info.trigger_edges.BL3, cfg.sig, [], NaN);
    info.euk_chl_cut = ci.cut; info.euk_ridge = ci.ridge;
    info.n_euk_lowchl = ci.n_lowchl; info.n_euk_dim = ci.n_dim; info.n_euk_highpe = ci.n_highpe;
    class(low) = 0;
    if isfield(info, 'label_ref'), info.label_ref.euk_chl_low = info.label_ref.euk_chl_low | low; end %flag 5 (class_labels)
end
info.euk_low = struct('ref', NaN, 'n', 0, 'basins', table);
% runs where BL3 is not a trigger channel (PE runs: SSC and GL2) have no BL3 trigger edge, so
% the low-chl Euk rule was skipped (AR28B 03Apr2018 PE C003N06: 161 Euks at BL3 -0.7, the
% run's Euks at 2.0). With euk_low.no_trigger_floor the BL3 detection floor stands in, and
% the at-the-trigger condition (max_above_edge) is dropped: there is no trigger pile in BL3
elB = NaN; sigL = cfg.sig;
if isfield(info.trigger_edges, 'BL3'), elB = info.trigger_edges.BL3;
elseif isfield(cfg.sig, 'euk_low') && isfield(cfg.sig.euk_low, 'no_trigger_floor') && cfg.sig.euk_low.no_trigger_floor && isfield(info, 'floor') && isfield(info.floor, 'BL3')
    elB = info.floor.BL3; sigL.euk_low.max_above_edge = Inf;
end
if isfield(cfg.sig, 'euk_low') && cfg.sig.euk_low.on && isfinite(elB)
    [lw, info.euk_low] = euk_low_cloud(class, info.features, sigL, elB);
    class(lw) = 0;
    if isfield(info, 'label_ref'), info.label_ref.euk_chl_low = info.label_ref.euk_chl_low | lw; end
end
% v2's wide-pulse rule (Pro-setting files, Nov 2026): events whose BL3 pulse is
% wider than the file's Syn-referenced A/H (info.trace.wide_pulse) are not Pro; the
% steps above can make Pro of events v2 left out, so the same exclusion applies here
info.n_pro_wide_wrapper = 0;
if isfield(info, 'trace') && isfield(info.trace, 'pro_wide_pulse')
    w = class == 7 & info.trace.pro_wide_pulse; %v2's adaptive Pro cut (info.pro_AH_max)
    class(w) = 0; info.n_pro_wide_wrapper = sum(w);
elseif isfield(info, 'trace') && isfield(info.trace, 'wide_pulse')
    w = class == 7 & info.trace.wide_pulse;
    class(w) = 0; info.n_pro_wide_wrapper = sum(w);
end
% A separate cluster on the BL3 trigger floor called Pro beside the real Pro (EN688
% C11N23 pro_hi, 14 m: v2 Pro component at size -1.96, BL3 -1.64 = edge + 0.14, chl:size
% 0.32 vs Pro 0.71, A/H -0.23 vs 0.00; 7,180 events, none hand Pro; BL3 valley at -1.30
% with 38 events/bin against peaks of 1,494 and 764). Where auto Pro BL3 (0.05 bins,
% 3-bin mean) has a peak within pro_floor.max_above_edge of the edge, a second peak at
% least pro_floor.min_sep above it, both >= pro_floor.min_peak, and a valley below
% pro_floor.max_valley_ratio x the smaller peak, Pro below the valley are unassigned
% (fired on no other held-out pro run, 105 runs)
info.pro_floor = struct('valley', NaN, 'n_removed', 0);
if cfg.sig.pro_floor.on && isfield(info.trigger_edges, 'BL3') && sum(class == 7) >= 200
    % ... on Pro plus the unassigned no-PE pool events at Pro size (pro_floor.pool, dev Dec 2026), so the valley test
    % does not depend on which trigger-floor events earlier Pro rules happened to take (EN688 (1) pro_hi C01N21:
    % a 28,600-event pile basin at BL3 -1.69 was seen only while the below-pool rescue added 3,600 floor events)
    pop_ = class == 7;
    if isfield(cfg.sig.pro_floor, 'pool') && cfg.sig.pro_floor.pool && isfield(info, 'trace') && isfield(info.trace, 'pool')
        q_ = quantile(info.features.size(class == 7), [0.05 0.95]);
        pop_ = pop_ | (info.trace.pool(:) & class == 0 & info.features.size >= q_(1) & info.features.size <= q_(2));
    end
    v = pro_floor_valley(info.features.BL3(pop_), info.trigger_edges.BL3, cfg.sig.pro_floor);
    if isfinite(v)
        f = class == 7 & info.features.BL3 < v;
        class(f) = 0; info.pro_floor = struct('valley', v, 'n_removed', sum(f));
    end
end
% Syn with little chl for their size and no Syn-like PE: faint particles on the chl
% trigger floor named Syn (AR77 pro_C13N16: 694 events at the BL3 edge, chl:size 0.17 vs
% Syn 1.51, GL2 1.1 below Syn). Pulse shape, spectrum and FSC/SSC do not separate them
% from hand-gated low-chl Syn (AUC 0.5); PE does: low-chl hand Syn keep their PE (PE:chl
% above the run's Syn), the particles have PE:chl at or below Syn or much less PE. Syn
% with chl:size more than floor_syn.dchl below the run's Syn median and (PE:chl below
% the Syn median or GL2 more than floor_syn.dGL2 below it) are unassigned (needs
% floor_syn.min_syn Syn), in floor_syn.runtypes (pro, CHL: in PE runs the net gain was ~0
% and AR43 PE C05N24 lost 822 hand Syn; held-out sets, 28 Nov 2026). EN644 pro_C23N13:
% 969 removed, none hand Syn (the dim end of the Syn diagonal below the hand gate).
% info.floor_syn.mask marks them whether or not the rule is applied
info.floor_syn = struct('on', false, 'n', 0, 'mask', false(size(class)));
if sum(class == 2) >= cfg.sig.floor_syn.min_syn
    F = info.features; fs = cfg.sig.floor_syn; sy = class == 2;
    rc = median(F.chlSSC(sy)); rp = median(F.PEchl(sy)); rg = median(F.GL2(sy));
    % reference from the run's Syn reference (floor_syn.ref_syn_ref, Dec 2026): the median of
    % all Syn sits in the junk where most "Syn" are faint particles (AR29 C10 N11 CHL: 544 of
    % 964 Syn, GL2 2.4 below the Syn cluster)
    if isfield(fs, 'ref_syn_ref') && fs.ref_syn_ref && isfield(info, 'syn_ref') && isstruct(info.syn_ref) && ...
            all(isfield(info.syn_ref, {'BL3' 'size' 'PEchl'})) && isfinite(info.syn_ref.BL3) && isfinite(info.syn_ref.size)
        rc = info.syn_ref.BL3 - info.syn_ref.size; rp = info.syn_ref.PEchl;
        if isfield(info, 'rule_ref') && isfield(info.rule_ref, 'syn_GL2') && isfinite(info.rule_ref.syn_GL2), rg = info.rule_ref.syn_GL2; end
    end
    m = sy & F.chlSSC < rc - fs.dchl & (F.PEchl < rp | F.GL2 < rg - fs.dGL2);
    apply = fs.on && (~isfield(fs, 'runtypes') || ismember(runtype, fs.runtypes));
    info.floor_syn = struct('on', apply, 'n', sum(m), 'mask', m);
    if apply, class(m) = 0; end
end
% Euks in a narrow upper PE:chl group with lower chl:size and no brighter PE than the run's
% other Euks (euk_mid_pe, Dec 2026): a line between the Syn and Euk lines in PE vs chl, just
% under the PE cut, mostly hand-none (EN655 (1) C01N11 / C07N13 PE, EN668 (1) C001N15 PE).
% A K-group fit to the Euks' [chl:size, PE:chl]; the group with the highest PE:chl is
% unassigned when it is narrow in PE:chl (SD <= max_sd), holds w(1)-w(2) of the Euks, sits
% min_dmu above the other groups' mean PE:chl and max_dchlSSC or more below their chl:size, is
% within max_syn_above of the Syn median PE:chl, and its median GL2 is no more than
% max_gl2_above above the other Euks' (the band is small dim cells; upper groups with brighter
% PE are hand Euk: EN688 C10N21 CHL, OTZ C06N24, MVCO MV432N04). EN608 Euks with raised PE are
% larger and brighter (not taken). Test bed (399 runs): fires in 11, unassigns 1,829 hand-none,
% 319 hand Syn, 164 hand Euk (103 in EN668 C001N15, the bright end of the band line)
info.euk_mid_pe = struct('n', 0, 'mu', NaN(2, 2), 'sdP', NaN, 'w', NaN);
if isfield(cfg.sig, 'euk_mid_pe') && cfg.sig.euk_mid_pe.on && ismember(runtype, cfg.sig.euk_mid_pe.runtypes)
    em = cfg.sig.euk_mid_pe; F = info.features;
    E = class == 1 & isfinite(F.PEchl) & isfinite(F.chlSSC); sy = class == 2 & isfinite(F.PEchl);
    if sum(E) >= em.min_n && sum(sy) >= cfg.sig.wrapper_min_syn_n
        rs = rng; rng(1, 'twister'); ws = warning('off', 'all');
        try, gm = fitgmdist(double([F.chlSSC(E) F.PEchl(E)]), em.K, 'Replicates', 3, 'RegularizationValue', 1e-4, 'Options', statset('MaxIter', 300)); catch, gm = []; end
        warning(ws); rng(rs);
        if ~isempty(gm)
            [~, o] = sort(gm.mu(:, 2), 'descend'); u = o(1); wr = gm.ComponentProportion(o(2:end));
            mr = wr * gm.mu(o(2:end), :) / sum(wr); sdP = sqrt(gm.Sigma(2, 2, u)); wu = gm.ComponentProportion(u);
            info.euk_mid_pe = struct('n', 0, 'mu', [mr; gm.mu(u, :)], 'sdP', sdP, 'w', wu);
            if gm.mu(u, 2) - mr(2) >= em.min_dmu && gm.mu(u, 1) - mr(1) <= em.max_dchlSSC && sdP <= em.max_sd && ...
                    wu >= em.w(1) && wu <= em.w(2) && median(F.PEchl(sy)) - gm.mu(u, 2) <= em.max_syn_above
                p = NaN(size(class)); p(E) = 0; q = posterior(gm, double([F.chlSSC(E) F.PEchl(E)])); p(E) = q(:, u);
                up = E & p > 0.5; dg = median(F.GL2(up)) - median(F.GL2(E & ~up)); info.euk_mid_pe.dGL2 = dg;
                if ~isfield(em, 'max_gl2_above') || dg <= em.max_gl2_above, class(up) = 0; info.euk_mid_pe.n = sum(up); end
            end
        end
    end
end
% every class's rules for every event (classifier review step 1, Nov 2026), as at the end of
% assign_class_v2: the steps above give classes without all of v2's checks (Pro without the
% Pro PE ceiling, restored Euks without the Euk chl:size or pile tests). The routes above
% that decide on a population (Euk restore, crypto from a Syn-named component, crypto kept)
% are marked in G so only the test they exist to override is skipped
if ~isempty(G)
    [class, info] = apply_class_rules(class, info, info.features, cfg.sig, G, 'rule_fail_wrapper');
end
% Syn cluster bottom below the PE:chl cut (syn_bottom, Dec 2026): has_pe's PE:chl cut comes from
% the Euk autofluorescence mode (euk_af_cut); where it sits at or above the Syn's own PE:chl mode,
% the lower half of the Syn cluster falls into the no-PE pool and is called Pro or Euk (EN688 (1)
% C01N24 CHL/pro/PE; EN706 C09N19 pro run a day later: cut -0.15, Syn mode -0.23, the same
% sample's CHL and PE runs -0.71). Where the cut is within trigger_below of the Syn mode or above,
% Pro, Euk and unassigned events below the cut are Syn if PE:chl is at or above the Syn's mirrored
% lower edge (mode - (97.5th percentile - mode)), size is within the Syn's (median - size_lo x
% (97.5th percentile - median) to the 97.5th percentile) and GL2:GL3 is at or above the Syn's 10th
% percentile. Moving the cut and refitting instead also moved a larger upper-PE Euk group (GL2:GL3
% ~0.55) to Syn or unassigned (EN687 C13N19 PE, EN688 C01N24 PE_hi). 12 cruises, 1,655 phyto
% runs: fires in 18 (EN688, EN687, EN706, EN644), 2,439 events to Syn, 229 hand Syn and 265 hand
% Pro among them (EN688 pro_hi hand Pro gates reach into the Syn)
info.syn_bottom = struct('applied', false, 'n', 0, 'mode', NaN, 'lo', NaN);
if isfield(cfg.sig, 'syn_bottom') && cfg.sig.syn_bottom.on && sum(class == 2) >= cfg.sig.syn_bottom.min_syn
    sb = cfg.sig.syn_bottom; Fs = info.features; s2 = class(:) == 2 & isfinite(Fs.PEchl(:)) & isfinite(Fs.size(:));
    e_ = -3:0.05:2; h_ = smoothdata(histcounts(Fs.PEchl(s2), e_), 'gaussian', 5); [~, im_] = max(h_); md_ = e_(im_) + 0.025;
    cut_ = cfg.sig.pe_min_PEchl; info.syn_bottom.mode = md_;
    if cut_ >= md_ - sb.trigger_below
        lo_ = md_ - (prctile(Fs.PEchl(s2), 97.5) - md_); sq = prctile(Fs.size(s2), [50 97.5]); g10 = prctile(Fs.GL2GL3(s2), 10);
        m_ = ismember(class(:), [0 1 7]) & Fs.PEchl(:) >= lo_ & Fs.PEchl(:) <= cut_ + 0.02 & Fs.size(:) >= sq(1) - sb.size_lo * (sq(2) - sq(1)) & ...
            Fs.size(:) <= sq(2) & Fs.GL2GL3(:) >= g10;
        class(m_) = 2; info.syn_bottom = struct('applied', any(m_), 'n', sum(m_), 'mode', md_, 'lo', lo_);
    end
end
% Syn-bearing events off the Syn's PE excitation ratio (synpart_b2g, 20 Dec 2026): a Syn on a
% particle, in a clump or with a Euk keeps the Syn's BL2:GL2 (PE excited by blue vs green), but
% the class 5/8/11 rules check PE only through GL2. Large low-chl particles whose BL2 is their own
% signal pass them (EN668 (1) C001N01 CHL: 327 class 8 at BL2-GL2 ~0.6 above Syn, SSC ~-0.1,
% chl:size 0.34, none hand Syn). Classes 5, 8 and 11 with BL2-GL2 above the run's Syn limit
% (99th percentile of Syn BL2-GL2, at least min_above above the Syn median) + margin are
% unassigned; events within sat_tol of the run's GL2 ceiling are exempt (GL2 saturation inflates
% BL2-GL2: EN644 C07N07). Needs min_syn Syn. 12 cruises, 1,674 phyto runs: 663 / 15,406 / 63
% class 5 / 8 / 11 removed (5.5% of class 8), 17 hand Syn among them
info.synpart_b2g = struct('applied', false, 'n', 0, 'limit', NaN);
if isfield(cfg.sig, 'synpart_b2g') && cfg.sig.synpart_b2g.on && sum(class == 2) >= cfg.sig.synpart_b2g.min_syn
    b = cfg.sig.synpart_b2g; Fb = info.features; x = Fb.BL2(:) - Fb.GL2(:); s2 = class(:) == 2 & isfinite(x);
    lim = max(median(x(s2)) + b.min_above, prctile(x(s2), 99)) + b.margin;
    gmax = max(Fb.GL2(isfinite(Fb.GL2)));
    rm = ismember(class(:), [5 8 11]) & x > lim & Fb.GL2(:) < gmax - b.sat_tol;
    class(rm) = 0; info.synpart_b2g = struct('applied', any(rm), 'n', sum(rm), 'limit', lim);
end
% Syn types and flags from the final classes (class_labels, classifier review step 2): v2's
% were set before the steps above changed classes
if isfield(info.trace, 'bead_ev'), class(info.trace.bead_ev) = 0; end %bead events: unassigned after the wrapper's rules too (sig.bead_ev)
if isfield(info, 'label_ref'), [class, info] = class_labels(class, info, cfg.sig); end
% SYBR carryover drift (sybr_comp, classifier step 31, Dec 2026): stain left in the fluidics by
% SYBR (hbac) runs raises large cells' BL1 (530 nm) through a phyto run while Syn stays flat.
% Drift = rise in median log(BL1-H / GL4-H) (GL4: chl under the green laser, not stained) from
% 20-40% to 80-100% of the run time, for large Euks (class 1 above their median size) and
% cryptos (3/4), each with >= 10 events in both windows. flag: the larger of the two is above
% sybr_comp.flag_min (249 preserved hold-out runs: median 0.15, 63 runs above 0.25; runs
% before any SYBR run in a session ~0.03). corrected: the crypto BL2 compensation was applied
info.sybr_drift = struct('euk', NaN, 'crypto', NaN, 'value', NaN, 'flag', false, 'corrected', field_or_false(info, 'sybr_comp'));
if isfield(cfg.sig, 'sybr_comp')
    pn = {fcshdr.par.name}; jt = find(strcmpi(pn, 'Time'), 1); j1 = find(strcmp(pn, 'BL1-H'), 1); j4 = find(strcmp(pn, 'GL4-H'), 1);
    if ~isempty(jt) && ~isempty(j1) && ~isempty(j4)
        tm = fcsdat(:, jt); tm = (tm - min(tm)) / max(max(tm) - min(tm), eps);
        xd = log10(max(fcsdat(:, j1), 1)) - log10(max(fcsdat(:, j4), 1));
        eu = class(:) == 1; if any(eu), eu = eu & info.features.size(:) > median(info.features.size(eu)); end
        grp = {eu, ismember(class(:), [3 4])}; dd = [NaN NaN];
        for q = 1:2
            a1 = grp{q} & tm >= 0.2 & tm < 0.4; a5 = grp{q} & tm >= 0.8;
            if sum(a1) >= 10 && sum(a5) >= 10, dd(q) = median(xd(a5)) - median(xd(a1)); end
        end
        info.sybr_drift.euk = dd(1); info.sybr_drift.crypto = dd(2); info.sybr_drift.value = max(dd);
        info.sybr_drift.flag = info.sybr_drift.value > cfg.sig.sybr_comp.flag_min;
    end
end
% Euk events with Syn-like BL2 in a narrow upper PE:chl band that carries on below the detritus
% cut (euk_pe_band, Dec 2026): a PE junk line between Syn and the Euks that runs up out of the
% unassigned low-chl cloud, which the 3-group fit above misses when it is a small share (EN655
% CHL C07N13), when two real Euk groups merge (EN655 PE C10N13) or when the junk outnumbers the
% Euks (EN668 CHL C007N04). Candidate groups: Euk PE:chl split at density valleys; a group that
% is not the lowest, is narrow (SD <= max_sd), is not of cells larger than the Euks by more than
% max_size_above (AR99 C02N16), and has at least min_cont x its size in unassigned events within
% dchl below the detritus cut at its PE:chl (10-90%) and size (5-95%). Within a candidate group,
% events whose BL2 lies at least min_bl2 of the way from the run's other Euks' BL2-vs-BL3 line to
% the Syn line are unassigned. Real higher-PE Euk lines (EN727 C19N07, EN644 C08N08, TN368
% C14N13, EN655 C07N03; user calls 30 Dec 2026) follow the Euk chl-size trend and sit at
% 0.08-0.37 of that distance, junk at 0.77-0.84 (EN668 C007N04, EN715 C10N02, EN655 C15N22).
% Ambiguous EN661 C12N06 (0.41) is left. Hold-out (296 CHL/PE runs, bbc5215): 322 unassigned,
% 10 hand Euk, 240 hand-none, 72 hand Syn; whole EN655+EN668: 2,252, 41 hand Euk. Run last, on
% the final classes it was scored on (earlier, unfinished classes widened EN668 C007N04's group
% past max_sd), and over the time gate only (events counted; process_cruise time_gate).
info.euk_pe_band = struct('n', 0, 'cont', [], 'modes', []);
if isfield(cfg.sig, 'euk_pe_band') && cfg.sig.euk_pe_band.on && ismember(runtype, cfg.sig.euk_pe_band.runtypes)
    ing = true(size(class(:))); it_ = find(strcmpi({fcshdr.par.name}, 'Time'), 1);
    if ~isempty(it_) && isfield(cfg.sig, 'time_burst') && isfield(cfg.sig.time_burst, 'gate_frac') && cfg.sig.time_burst.gate_frac < 1
        full_ = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime]));
        ing = fcsdat(:, it_) <= full_ & fcsdat(:, it_) > full_ * (1 - cfg.sig.time_burst.gate_frac); %process_cruise time_gate
    end
    [class, info.euk_pe_band] = euk_pe_band(class, info.features, cfg.sig.euk_pe_band, cfg.sig.detritus_max_chlSSC, ing);
end
% GL3-rich line above the Euks in GL2 vs BL3 (cfg.sig.euk_gl3_excess): a low-chl line above the
% Euk GL2-vs-BL3 line whose green-excited emission is GL3-rich (GL2:GL3 below the Euks') runs
% into the junk cloud; real higher-PE Euk lines are PE-rich (GL2:GL3 above the Euks'). The
% threshold above the Euk line (fitted on the brighter half) rises in 0.1 steps until the events
% above it are GL3-rich by min_drop; there, events with GL2:GL3 ev_drop below the Euk median and
% chl below the Euk median are unassigned (EN655 C03N19, EN668 C007N04; user 1 Jan 2027).
% EN655 (1) C01N11's small low-chl blob is small Euks and stays (user call). Whole EN655, EN668,
% EN715, EN661, EN727, EN644, TN368 (1,063 runs): 30 runs, 2,387 hand-none, 78 hand Euk; hold-out
% (296 CHL/PE): 11 runs, 347 hand-none, 59 hand Euk, no run worse than -0.002. discrete 2027-01-01b
info.euk_gl3_excess = struct('n', 0, 't', NaN, 'dG', NaN);
if isfield(cfg.sig, 'euk_gl3_excess') && cfg.sig.euk_gl3_excess.on && ismember(runtype, cfg.sig.euk_gl3_excess.runtypes)
    ing = true(size(class(:))); it_ = find(strcmpi({fcshdr.par.name}, 'Time'), 1);
    if ~isempty(it_) && isfield(cfg.sig, 'time_burst') && isfield(cfg.sig.time_burst, 'gate_frac') && cfg.sig.time_burst.gate_frac < 1
        full_ = 1000 * etime(datevec([fcshdr.date ' ' fcshdr.stoptime]), datevec([fcshdr.date ' ' fcshdr.starttime]));
        ing = fcsdat(:, it_) <= full_ & fcsdat(:, it_) > full_ * (1 - cfg.sig.time_burst.gate_frac); %process_cruise time_gate
    end
    [class, info.euk_gl3_excess] = euk_gl3_excess(class, info.features, cfg.sig.euk_gl3_excess, ing);
end
info.pro = pro_completeness(info, class, cfg);
info.discrete_cfg = cfg.sig;
end

function v = field_or_false(s, f)
v = isfield(s, f) && s.(f);
end

function v = pro_floor_valley(b, e, pf)
% BL3 valley between a trigger-floor peak and a higher Pro peak (NaN if none)
v = NaN; b = b(isfinite(b));
ed = e:0.05:max(b) + 0.05; if numel(ed) < 8, return, end
s = movmean(histcounts(b, ed), 3); x = ed(1:end - 1) + 0.025;
lo = find(x <= e + pf.max_above_edge); if isempty(lo), return, end
[pl, il] = max(s(lo)); il = lo(il);
up = find(x >= x(il) + pf.min_sep); if isempty(up), return, end
[ph, ih] = max(s(up)); ih = up(ih);
[pv, iv] = min(s(il:ih)); iv = iv + il - 1;
if pl >= pf.min_peak && ph >= pf.min_peak && pv <= pf.max_valley_ratio * min(pl, ph) && iv > il && iv < ih
    v = x(iv);
end
end

function [class, s] = large_pro(class, info, cfg, pro_run)
% Large, bright Pro (deep samples, e.g. EN688 C1N18: size ~ -1.0, larger than Syn)
% fall outside v2's Pro size rule (pro_max_SSC) and are named Euk. Among the
% no-PE "Euks" (class 1) fit 1-3 groups in [chl:size, GL2:GL3] (BIC); the
% lowest chl:size group becomes Pro only if it is lower than the other Euk
% groups by at least lp_min_d_chlSSC (chl:size) and lp_min_d_GL2GL3, lp_min_sep
% of its SDs away, small (median size < Syn + lp_size_above_syn) and dim
% (median BL3 < lp_max_BL3); its events under those size and BL3 limits move, if at
% least lp_min_gmm_n.
% Hand-gated preserved Pro vs Euks at size -1.3 to -0.6: chl:size 1.09 vs 1.70,
% GL2:GL3 -0.10 vs 0.34 (single events overlap; GL3 near its floor).
g = cfg.sig;
s = struct('accepted', false, 'n', 0, 'method', '', 'mu', [], 'sep', NaN, 'ncand', 0, 'lda_n', 0, 'lda_median', NaN, 'lda_frac', NaN, 'n_extended', 0);
F = info.features;
syn_size = wrapper_syn_size(info, g);
% the fixed-boundary fallback (large_pro_lda; its candidates need chl:size >= lp_min_chlSSC,
% since the boundary favours low chl:size and took detritus in EN655 C15N09): Pro runs, and CHL runs where v2 has
% already named a Pro component (v2 judges Pro against Syn since Nov 2026 and can name
% a slice of a large Pro cluster Pro, the rest Euk; the pool is then almost all Pro
% and the group fit finds no split: AR38 C11N13, EN688 C8N19 CHL runs)
use_lda = pro_run || (isfield(info, 'comp') && istable(info.comp) && any(strcmp(info.comp.Properties.VariableNames, 'label')) && any(info.comp.label == 7));
% v2 now unassigns small, dim no-PE "Euks" as Pro-like (euk_prolike, Nov 2026);
% those are exactly the large-Pro candidates, so they rejoin the Euk pool here
euk = class == 1;
if isfield(info, 'trace') && isfield(info.trace, 'after_syncheck')
    nope_ = F.PEchl < g.pe_min_PEchl;
    % no PE by v2's own test (lp_pool_abs_pe, Dec 2026): GL2 at or below pe_min, rather than a
    % PE:chl cut. Pro have no PE: GL2 sits on its floor (~ -2), so PE:chl rises as chl dims and
    % the fixed cut sliced off the dim side of the Pro cloud (AR92 preserved(2) C20N12 pro: 229
    % of 336 missed hand Pro had PE:chl above -1.21; 54 carry PE by has_pe)
    if isfield(g, 'lp_pool_abs_pe') && g.lp_pool_abs_pe && isfield(info.trace, 'has_pe'), nope_ = ~info.trace.has_pe; end
    euk = euk | (class == 0 & info.trace.after_syncheck == 1 & nope_); %(any later v2 step that unassigned a no-PE Euk: AR92 C20N07 CHL, 399 of 995 hand Pro)
    % (no PE, as the other addition below: classifier review step 3. In EN706 C20N16 CHL pro 6
    % Syn-PE events entering here moved the fit from 1,070 to 490 Pro; across the held-out
    % Pro and CHL runs the test changed 15 of 204, net 137 events toward the hand gates)
    % ... and unassigned no-PE chlorophyll events that v2 never made Euk: since Nov 2026
    % v2 leaves components larger than pro_max_size_abs (-1.15) unnamed rather than Euk
    % (HB1907 C15N03 Pro run: 2415 of 4544 hand Pro, size ~ -1.07)
    % (only events above that ceiling: all unassigned no-PE events added false Pro from
    % small particles in 7 hand-zero runs, e.g. EN706 C02N10 679)
    % (whole components, not single events: the HB1907 C15N03 Pro-run Pro component sits
    % at mean size -1.14, so a per-event size cut dropped half of it; v2 lists the
    % components it rejected as Pro in info.pro_comp_rejected; floor groups are small
    % and stay out by the size condition)
    if use_lda && isfield(g, 'pro_max_size_abs') && isfield(info, 'pro_comp_rejected') && ~isempty(info.pro_comp_rejected) && isfield(info, 'gmm')
        mu = info.comp; rj = info.pro_comp_rejected(:);
        rj = rj(mu.SSC(rj) > g.pro_max_size_abs - 0.1 & mu.PEchl(rj) < g.pe_min_PEchl & mu.chlSSC(rj) >= g.lp_min_chlSSC);
        if ~isempty(rj)
            hc = info.trace.has_chl; ci = zeros(size(class));
            ci(hc) = cluster(info.gmm, [F.size(hc) F.BL3(hc) F.PEchl(hc) F.GL2GL3(hc)]);
            euk = euk | (class == 0 & ismember(ci, rj) & F.PEchl < g.pe_min_PEchl);
        end
    end
end
if sum(euk) < g.lp_min_n && use_lda, [class, s] = large_pro_lda(class, F, syn_size, g, s, euk); return, end
% Fit on all the file's Euks (the larger Euks are the reference group: in deep
% samples the small dim "Euks" can be almost all Pro); K = 1-3 by BIC
cand = find(euk & isfinite(F.GL2GL3) & isfinite(F.chlSSC));
% events below the Pro chl:size floor (detritus-like) are left out of the fit: with them in,
% the lowest group was either a detritus group (rejected by lp_min_chlSSC, so the fixed
% boundary ran) or detritus merged with the Pro (accepted), depending on the random start
% (EN687 pro_C05N08: 498-625 vs 1280 Pro across seeds)
if g.lp_fit_above_floor, cand = cand(F.chlSSC(cand) >= g.lp_min_chlSSC); end
s.ncand = numel(cand);
if numel(cand) < g.lp_min_n, return, end
X = [F.chlSSC(cand) F.GL2GL3(cand)];
% diagnostic (cfg.sig.lp_diag_seeds, not set in the config): the fit decision across seeds, s.diag rows
% [K sep d_chlSSC d_GL2GL3 n_pro], n_pro 0 where another test fails (classes unchanged)
if isfield(g, 'lp_diag_seeds') && ~isempty(g.lp_diag_seeds)
    s.diag = NaN(numel(g.lp_diag_seeds), 5); rs = rng; %[K sep d_chlSSC d_GL2GL3 n_pro if all other tests pass, else 0]
    for k = 1:numel(g.lp_diag_seeds)
        bk = lp_fit(X, g.lp_diag_seeds(k), g);
        if isempty(bk) || bk.NumComponents < 2, s.diag(k, 1) = 1; continue, end
        [sk, dk, lk] = lp_sep(bk); pk = posterior(bk, X); ik = pk(:, lk) > 0.5;
        okk = dk(1) >= g.lp_min_d_chlSSC && dk(2) >= g.lp_min_d_GL2GL3 && bk.mu(lk, 1) >= g.lp_min_chlSSC ...
            && median(F.size(cand(ik))) < syn_size + g.lp_size_above_syn && median(F.BL3(cand(ik))) < g.lp_max_BL3;
        nk = sum(ik & F.size(cand) < syn_size + g.lp_size_above_syn & F.BL3(cand) < g.lp_max_BL3);
        s.diag(k, :) = [bk.NumComponents sk dk nk * okk];
    end
    rng(rs);
end
best = lp_fit(X, cfg.seed, g);
if isempty(best) || best.NumComponents < 2
    if use_lda, [class, s] = large_pro_lda(class, F, syn_size, g, s, euk); end
    return
end
p = posterior(best, X);
[s.sep, d, lo, mo] = lp_sep(best);
inlo = p(:, lo) > 0.5;
s.mu = [best.mu(lo, :) median(F.size(cand(inlo))) median(F.BL3(cand(inlo))); mo NaN NaN];
ok = d(1) >= g.lp_min_d_chlSSC && d(2) >= g.lp_min_d_GL2GL3 && s.sep >= g.lp_min_sep && best.mu(lo, 1) >= g.lp_min_chlSSC ...
    && s.mu(1, 3) < syn_size + g.lp_size_above_syn && s.mu(1, 4) < g.lp_max_BL3;
pro = cand(inlo & F.size(cand) < syn_size + g.lp_size_above_syn & F.BL3(cand) < g.lp_max_BL3);
if ~ok || numel(pro) < max(g.lp_min_group_n, g.lp_min_gmm_n)
    if use_lda, [class, s] = large_pro_lda(class, F, syn_size, g, s, euk); end
    return
end
% trigger pile (lp_pile_test, dev Dec 2026): the group must pass the trigger-noise pile test the
% basin route applies (v2 edge_pop_is_pile, same settings): chl pulses more than pile_AH_below_ref
% shorter than the run's pulse reference, or thin (chl SD below pile_max_sd_chl), mostly within 0.1
% of the BL3 trigger and flat (|rho| below pile_max_rho). AR29 preserved C11N13 and C56N6 CHL: 459
% and 683 "Pro" on the BL3 trigger edge (median 0.05-0.09 above it), chl SD 0.036, pulses 0.17 short
if isfield(g, 'lp_pile_test') && g.lp_pile_test && isfield(info.trigger_edges, 'BL3') && isfield(info, 'pulse_ref_AH')
    x = F.BL3(pro); e = info.trigger_edges.BL3; s.pile_dAH = median(F.BL3_AH(pro), 'omitnan') - info.pulse_ref_AH;
    s.pile_sd = 1.4826 * mad(x, 1); rho = corr(F.size(pro), x, 'Type', 'Spearman');
    if (isfinite(s.pile_dAH) && s.pile_dAH < -g.pile_AH_below_ref) || (s.pile_sd < g.pile_max_sd_chl && mean(x - e < 0.1) > g.pile_min_frac_edge && abs(rho) < g.pile_max_rho)
        s.rejected_pile = true; return
    end
end
% ... and not much smaller than the Syn (lp_min_dsyn): large Pro are Syn-sized or larger; a group
% well below the Syn size is dim small Euks or noise lifted off the trigger (EN608 preserved
% settings_C019N09(1) CHL: 342 false Pro, group size 0.49 below Syn; real large-Pro groups in the
% hold-out sets -0.25 to +0.28, AR61B, AR92 C12N02)
s.dsyn = s.mu(1, 3) - syn_size;
if isfield(g, 'lp_min_dsyn') && isfinite(g.lp_min_dsyn) && s.dsyn < g.lp_min_dsyn, s.rejected_small = true; return, end
class(pro) = 7;
s.accepted = true; s.n = numel(pro); s.method = 'gmm';
end

function best = lp_fit(X, seed, g)
% large_pro group fit: K = 1-3 in [chl:size, GL2:GL3], best BIC (K > 1 must win by 10)
rng(seed, 'twister') %(state not restored, as before: later fits continue from it)
reps = 3; if isfield(g, 'lp_replicates'), reps = g.lp_replicates; end
opts = statset('MaxIter', 300);
best = []; bic = Inf;
for K = 1:3
    try
        gk = fitgmdist(X, K, 'RegularizationValue', 1e-3, 'Replicates', reps, 'Options', opts);
    catch
        continue
    end
    if gk.BIC < bic - 10 * (K > 1), best = gk; bic = gk.BIC; end
end
end

function [sep, d, lo, mo] = lp_sep(best)
% separation of the lowest chl:size group from the weighted mean of the others, in the
% lowest group's own SDs (Mahalanobis)
[~, lo] = min(best.mu(:, 1));
others = setdiff(1:best.NumComponents, lo);
w = best.ComponentProportion(others) / sum(best.ComponentProportion(others));
mo = w * best.mu(others, :); %weighted mean of the other Euk groups
d = mo - best.mu(lo, :);
S = best.Sigma(:, :, lo);
sep = sqrt(d / S * d');
end

function [class, s] = large_pro_lda(class, F, syn_size, g, s, euk)
% Pro runs: Pro can outnumber the Euks so much that the group fit splits the Pro
% instead of separating them from the Euks (AR38 C11N13, EN688 C11N18: 0 Pro vs
% hand 4232 and 1942). Fixed discriminant from hand-gated preserved Pro vs Euks
% (size -1.6 to -0.6, BL3 < 1; 90% of Pro, 6% of Euks on the Pro side). The
% small, dim no-PE "Euks" on the Pro side move to Pro if there are at least
% lp_min_group_n and their median score is at least lp_lda_min_median: files
% with hand Pro 1.3-9.5 (24 of 27 above 2), Euk-only files up to 1.8; or, where
% at least lp_lda_dominant(1) of the candidates are on the Pro side (Euk-only
% files up to 0.69; AR38 C11N13, EN688 C11N18 pro runs 0.84, 0.83), median at
% least lp_lda_dominant(2)
cand = find(euk & isfinite(F.GL2GL3) & isfinite(F.chlSSC) ...
    & F.size < syn_size + g.lp_size_above_syn & F.BL3 < g.lp_max_BL3 & F.chlSSC >= g.lp_min_chlSSC);
sc = g.lp_lda(1) * F.chlSSC(cand) + g.lp_lda(2) * F.GL2GL3(cand) + g.lp_lda(3);
side = sc > 0;
s.lda_n = sum(side); s.lda_median = median(sc(side)); s.lda_frac = mean(side);
dominant = s.lda_frac >= g.lp_lda_dominant(1) && s.lda_median >= g.lp_lda_dominant(2);
% only the dominant route (dev Dec 2026): the median-score route (lp_lda_min_median, from
% Euk-only files up to 1.8) no longer filters anything, since v2's no-PE rules leave small
% dim no-PE events below Syn in the candidate pool, which score 2.6-7.2; in 46 preserved
% runs it took 6,075 false Pro (hand-none bands below Syn in Pro runs without hand Pro:
% AR38 C14N03, EN687 C26N05, EN644 C02N17, EN706 C02N10), and no usable hand Pro
% (a smaller group in the dominant route: lp_lda_min_n_dominant, dev Dec 2026; EN688 C10N17 pro: 44
% events on the Pro side, 79%, median 1.38; the paired CHL run's group fit takes 166, hand Pro 118)
mn_ = g.lp_min_group_n; if isfield(g, 'lp_lda_min_n_dominant'), mn_ = g.lp_lda_min_n_dominant; end
if s.lda_n < mn_ || ~dominant, return, end
n_pro_before = sum(class == 7);
class(cand(side)) = 7;
% the fixed boundary is applied event by event and can cut through the Pro cluster: its
% brighter part (GL2:GL3 and chl:size slightly higher) lands on the Euk side and stays
% Euk (AR39B C13N04 Pro run: 104 of 848 hand Pro). Extend the Pro to the remaining
% candidates within the picked Pro's own spread in [size BL3 GL2GL3] (chi2 quantile
% lp_extend_p; chl:size = BL3 - size, so it adds nothing); the real Euks sit well apart (BL3 ~1.7, GL2:GL3 ~ +0.5).
% Only where the picked group is the run's main Pro (v2 named fewer Pro): a small
% Euk-side sliver next to v2's Pro (EN720 C14N14(1): 290 vs 4700) spreads over the
% Euks, and extending it took 1216 of 2337 hand Euks
s.n_extended = 0;
if isfinite(g.lp_extend_p) && s.lda_n > n_pro_before
    X = [F.size F.BL3 F.GL2GL3];
    P = X(cand(side), :);
    rest = cand(~side);
    if size(P, 1) >= 20 && ~isempty(rest)
        dx = X(rest, :) - median(P, 1);
        d2 = sum((dx / cov(P)) .* dx, 2);
        ext = rest(d2 < chi2inv(g.lp_extend_p, size(X, 2)));
        class(ext) = 7; s.n_extended = numel(ext);
    end
end
s.accepted = true; s.n = s.lda_n + s.n_extended; s.method = 'lda';
end

function [class, s] = pro_component_swap(class, info, cfg)
% Pro runs: v2 names a Pro-like component Euk when it is as large as Syn (size >=
% Syn - 0.1). Preserved Pro can be (EN655 C15N09: Pro component size -1.25, Syn
% -1.24), so the real, compact Pro cluster is named Euk (then unassigned as
% Pro-like), while dimmer groups below it are named Pro: the pile of small faint
% particles on the chl trigger floor (BL3 -1.03, edge -1.15) and a broad faint
% group between floor and Pro (BL3 -0.55). Where a compact no-PE component, at
% least pc_min_above_edge above the edge, no larger than Syn + pc_max_size_above_syn,
% with chl:size below Syn's by pc_chlSSC_below_syn(1)-(2) (Pro 0.28-0.86 below)
% and on the Pro side of the Pro-vs-Euk spectral boundary, is named Euk and every
% component named Pro is at least pc_min_below_cand dimmer, that component is the
% Pro and the dimmer Pro components are unassigned (events within its spread stay).
g = cfg.sig;
s = struct('applied', false, 'n_to_pro', 0, 'n_to_0', 0, 'pro_comp', [], 'floor_comp', []);
if ~isfield(info, 'gmm') || isempty(info.gmm) || ~isfield(info.trigger_edges, 'BL3'), return, end
mu = info.comp; gm = info.gmm; edge = info.trigger_edges.BL3;
if ~any(mu.label == 2), return, end
w = mu.weight(mu.label == 2) / sum(mu.weight(mu.label == 2));
syn_size = w' * mu.SSC(mu.label == 2); syn_chl = w' * mu.chlSSC(mu.label == 2);
sdBL3 = sqrt(squeeze(gm.Sigma(2, 2, :)));
if any(strcmp(mu.Properties.VariableNames, 'sd_BL3')), sdBL3 = mu.sd_BL3; end %v2's robust (narrow-pulse) SD where given
cand = mu.label ~= 2 & mu.PEchl < g.pe_min_PEchl & mu.BL3 > edge + g.pc_min_above_edge & mu.BL3 < g.pro_max_BL3 ...
    & mu.SSC < syn_size + g.pc_max_size_above_syn & sdBL3(:) <= g.pro_max_sd_BL3 ...
    & mu.chlSSC < syn_chl - g.pc_chlSSC_below_syn(1) & mu.chlSSC > syn_chl - g.pc_chlSSC_below_syn(2) ...
    & g.lp_lda(1) * mu.chlSSC + g.lp_lda(2) * mu.GL2GL3 + g.lp_lda(3) > 0; %Pro side of the Pro-vs-Euk boundary (large_pro_lda)
if ~any(cand), return, end
% every component named Pro must sit clearly below the candidate (otherwise v2's naming stands)
% (the candidate may itself be named Pro: since Nov 2026 v2 can name it Pro and still
% name the floor pile Pro too, EN655 C15N09). Every other component named Pro must sit
% clearly below the candidate, and at least one must exist (otherwise v2's naming stands)
on_floor = mu.label == 7 & ~cand; %(the components replaced; name kept for info)
% ... except bottom slices v2 restored as part of an accepted Pro cluster (info.pro_comp_slice)
slice = false(height(mu), 1);
if isfield(info, 'pro_comp_slice') && ~isempty(info.pro_comp_slice), slice(info.pro_comp_slice) = true; end
if isfield(info, 'pro_comp_adjoin') && ~isempty(info.pro_comp_adjoin), slice(info.pro_comp_adjoin) = true; end %(and Syn-sized parts v2 joined to an accepted Pro cluster)
on_floor = on_floor & ~slice;
if ~any(on_floor) || any(on_floor & mu.BL3 > max(mu.BL3(cand)) - g.pc_min_below_cand), return, end
F = info.features; hc = info.trace.has_chl;
comp = zeros(size(class));
comp(hc) = cluster(gm, [F.size(hc) F.BL3(hc) F.PEchl(hc) F.GL2GL3(hc)]);
to_pro = ismember(comp, find(cand)) & ismember(class, [0 1 7]) & F.PEchl < g.pe_min_PEchl;
% events v2 made Pro outside the new Pro component (the floor pile, and catch-all
% events given Pro by their closeness to it) stay Pro only within the new Pro
% component's own spread (cfg.outlier_p, as v2's outliers)
X = [F.size F.BL3 F.PEchl F.GL2GL3];
ic = find(cand); d2 = inf(size(class));
for k = ic(:)'
    dx = X - gm.mu(k, :);
    d2 = min(d2, sum((dx / gm.Sigma(:, :, k)) .* dx, 2));
end
to_0 = class == 7 & ~to_pro & ~ismember(comp, find(slice)) & ~(d2 < chi2inv(cfg.outlier_p, size(X, 2)));
% ... and with chl:size near the new Pro's (the spread test has no chl:size: EN655
% C15N09 kept 337 low-chl events, chl:size median 0.32 vs Pro 1.10)
cs = F.chlSSC(to_pro);
if numel(cs) >= 20
    to_0 = to_0 | (class == 7 & ~to_pro & ~ismember(comp, find(slice)) & F.chlSSC < median(cs) - g.pro_chlSSC_sd * 1.4826 * mad(cs, 1));
end
class(to_0) = 0; class(to_pro) = 7;
s = struct('applied', true, 'n_to_pro', sum(to_pro), 'n_to_0', sum(to_0), 'pro_comp', find(cand)', 'floor_comp', find(on_floor)');
end

function [class, s] = pe_syn_trim(class, info, cfg)
% PE-triggered runs: a separate faint group at the PE (GL2) trigger, below the Syn
% cluster in chl, passes v2's broad Syn checks (EN617 PE runs: 2,200-4,600 per run,
% left out by the hand gates). Unlike the dim Syn tail of the tuning cruises, which runs
% continuously down the Syn diagonal to the trigger, it is set off from the Syn by a
% density valley in chl. If the chl (BL3) density of this run's Syn has a lower peak
% at least pesyn_gap_min_below below the main peak and the valley between them is
% under pesyn_gap_depth of that lower peak, Syn below the valley and within
% pesyn_near_edge of the PE trigger are unassigned. Runs without such a valley are
% left alone (tuning PE runs: no valley found; TN368: the faint group merges with
% the Syn, not caught). The lower peak must sit within pesyn_low_peak_max_above_band of the
% no-chl band (info.chl_band): a lower peak further up is a second, dimmer Syn population on
% the Syn line, which the trim would cut across at pesyn_near_edge (AR43 C05N24: 1,017 hand Syn;
% EN608 C014N09, user call 30 Dec 2026). Lower peaks where the trim removes noise: 0.21-0.42
g = cfg.sig; F = info.features;
s = struct('applied', false, 'n', 0, 'gap', -Inf, 'low_peak', NaN, 'offline_resid', NaN, 'offline', false);
if ~isfield(info.trigger_edges, 'GL2') || ~isfinite(g.pesyn_gap_depth), return, end
e = info.trigger_edges.GL2;
syn = class == 2 & isfinite(F.BL3);
% the faint group is found among the Syn and the events v2's catch-all proposed as Syn
% that meet every Syn rule but the detritus chl:size test: the catch-all's Syn rule
% (step 1) rejects part of the group at detritus chl:size, and the valley test must not
% depend on how much of the group is left (EN617 C12N16: with only the kept part no lower
% peak was found and ~1,000 faint events stayed Syn; EN720 C16N19: the trim fired where
% it had not). This is the set the trim was tuned on (the catch-all before step 1)
grp = syn;
if isfield(info.trace, 'catchall_syn_proposed') && isfield(info, 'rule_ref')
    Gd = info.rule_ref; Gd.syn_det_rel = -Inf; % detritus test off
    Md = class_rules(F, Gd, g);
    grp = (syn | (info.trace.catchall_syn_proposed & Md(:, 3))) & isfinite(F.BL3);
end
x = F.BL3(grp);
if numel(x) < 200, return, end
[fk, gk] = ksdensity(x, 'NumPoints', 400, 'Bandwidth', g.pesyn_gap_bw);
[~, ip] = max(fk);
lm = find(fk(2:end-1) > fk(1:end-2) & fk(2:end-1) >= fk(3:end)) + 1;
lm = lm(gk(lm) < gk(ip) - g.pesyn_gap_min_below);
if isempty(lm), return, end
[pl, jl] = max(fk(lm)); jl = lm(jl); s.low_peak = gk(jl);
[vm, jv] = min(fk(jl:ip)); jv = jl - 1 + jv;
if isfield(g, 'pesyn_low_peak_max_above_band') && isfield(info, 'chl_band') && isfinite(info.chl_band) && gk(jl) > info.chl_band + g.pesyn_low_peak_max_above_band
    % second, dimmer group well above the no-chl band: kept as Syn when it continues the Syn
    % PE-chl line (AR43 C05N24, hand Syn), unassigned whole when it sits off that line
    % (EN608 C014N09: 0.42 above, not hand Syn; user call 31 Dec 2026)
    if ~isfield(g, 'pesyn_offline_resid') || ~isfinite(g.pesyn_offline_resid) || vm >= g.pesyn_gap_depth * pl, return, end
    lo2 = syn & F.BL3 < gk(jv); up2 = syn & F.BL3 >= gk(jv);
    if sum(lo2) < g.pesyn_gap_min_n || sum(up2) < g.pesyn_gap_min_n, return, end
    b_ = robustfit(F.BL3(up2), F.GL2(up2)); r_ = F.GL2 - (b_(1) + b_(2) * F.BL3);
    s.offline_resid = median(r_(lo2));
    if s.offline_resid < g.pesyn_offline_resid, return, end
    class(lo2) = 0;
    s.applied = true; s.n = sum(lo2); s.gap = gk(jv); s.low_peak = gk(jl); s.offline = true;
    return
end
if vm >= g.pesyn_gap_depth * pl || sum(x < gk(jv)) < g.pesyn_gap_min_n, return, end
low = syn & F.BL3 < gk(jv) & F.GL2 <= e + g.pesyn_near_edge;
class(low) = 0;
s.applied = true; s.n = sum(low); s.gap = gk(jv); s.low_peak = gk(jl);
end

function [class, s] = pe_trigger_band(class, info, g)
% Syn within B.w of the GL2 trigger are unassigned when non-Syn events on the Syn line there
% (PE:chl within B.pe_tol of the run's Syn, size within B.size_win of the Syn size) outnumber
% them by more than B.ratio. 387 hand-labelled preserved PE runs (w 0.05, ratio 8): 20 runs,
% 1,512 non-hand Syn removed, 25 hand Syn lost
B = g.pe_trigger_band; F = info.features;
s = struct('applied', false, 'n', 0, 'n_syn', 0, 'n_other', 0, 'ratio', NaN);
if ~isfield(info, 'rule_ref') || ~isfield(info.rule_ref, 'syn_PEchl'), return, end
syn_size = wrapper_syn_size(info, g);
band = F.GL2 < info.trigger_edges.GL2 + B.w;
sy = class(:) == 2 & band;
oth = class(:) ~= 2 & band & abs(F.PEchl - info.rule_ref.syn_PEchl) < B.pe_tol & F.size > syn_size + B.size_win(1) & F.size < syn_size + B.size_win(2);
s.n_syn = sum(sy); s.n_other = sum(oth); s.ratio = s.n_other / max(1, s.n_syn);
if s.n_syn < B.min_band || s.ratio <= B.ratio, return, end
class(sy) = 0; s.applied = true; s.n = s.n_syn;
end

function p = pro_completeness(info, class, cfg)
% where the Pro cluster sits relative to the chl (BL3) trigger edge
% lower_bound is false only where the cluster is shown complete; fewer than
% pro_edge_min_n Pro cannot show it (calibrate_pro_chl: CHL runs with 52-249
% Pro well above the edge had 1-2% of the Pro run's Pro)
p = struct('n', sum(class == 7), 'peak_above_edge', NaN, 'frac_near_edge', NaN, 'lower_bound', true, 'n_lowchl', 0, 'frac_lowchl', NaN, 'uncertain', false);
% Pro-like events left unassigned for low chl:size: no PE, no larger than Syn +
% lp_size_above_syn, in the Pro's own BL3 range, chl:size below lp_min_chlSSC. Many of
% them next to the Pro mean the sample's Pro are not separable from faded or detrital
% particles and the Pro count is uncertain (EN687 pro_C10N10: 578 such events beside 770
% Pro, frac 0.43; hand gate unusable)
F = info.features; g = cfg.sig;
if p.n >= g.lp_min_group_n
    syn_size = wrapper_syn_size(info, g);
    b = prctile(F.BL3(class == 7), [5 95]);
    low = class == 0 & F.PEchl < g.pe_min_PEchl & F.size < syn_size + g.lp_size_above_syn ...
        & F.BL3 >= b(1) & F.BL3 <= b(2) & F.chlSSC < g.lp_min_chlSSC;
    p.n_lowchl = sum(low); p.frac_lowchl = p.n_lowchl / (p.n_lowchl + p.n);
    p.uncertain = p.frac_lowchl > g.pro_lowchl_max_frac;
end
if ~isfield(info.trigger_edges, 'BL3') || p.n < cfg.sig.pro_edge_min_n, return, end
x = info.features.BL3(class == 7) - info.trigger_edges.BL3;
g = linspace(0, 3, 301);
d = ksdensity(x, g, 'bandwidth', 0.05);
[~, k] = max(d);
p.peak_above_edge = g(k);
p.frac_near_edge = mean(x < cfg.sig.pro_edge_band);
p.lower_bound = p.peak_above_edge < cfg.sig.pro_lb_min_peak_above_edge | p.frac_near_edge > cfg.sig.pro_lb_max_frac_near_edge;
end

function s = wrapper_syn_size(info, sig)
% Syn size for the wrapper's steps: v2's Syn reference (info.rule_ref.syn_size: peak of
% the checked Syn no larger than syn_ref_max_size, taken again after v2's moves), not the
% median of class 2, which moves with a few large events named Syn (classifier review
% step 4); syn_size_default where v2 returned no reference
s = sig.syn_size_default;
if isfield(info, 'rule_ref') && isfield(info.rule_ref, 'syn_size'), s = info.rule_ref.syn_size; end
end

function [class, s] = pe_catchall_group(class, info, G)
% PE runs: catch-all "Syn" that are a separate low-chl particle group (classifier step 25).
% v2's catch-all gives leftover events the class of their nearest assigned neighbours; in
% PE-triggered runs the top of the low-chl particle cloud lies next to the Syn and becomes
% "Syn". Real dim Syn below the main-rule Syn (EN668 C002N17: 18,000 catch-all Syn, nearly
% all hand-gated) are also catch-all, so no cut on the Syn's own chl or PE range works (96
% PE hold-out runs: every percentile cut removed more hand Syn than other events). The cloud
% differs as a group: about 0.8 log10 below the Syn chl-size trend, GL2:GL3 raised by about
% 0.2 (lower BL2:GL2), poor chl pulse shape (area/height; chl at or below the width
% threshold), and made of catch-all events. Three groups are fitted to the catch-all Syn plus
% up to G.max_main main-rule Syn in [BL3 minus the Syn chl-size trend, GL2:GL3], both
% relative to the main-rule Syn medians. The lowest-chl group is cut when its centre is at
% least -G.max_r below in chl and G.min_dG above in GL2:GL3, at least G.min_fca of its
% events are catch-all, and at least G.min_ahlo have BL3 area/height below the main-rule
% Syn 5th percentile. A second group between it and the main Syn is cut too when it meets
% G.second (the upper part of the same cloud, split off by the fit: EN720 C16N19,
% EN617 C17N17). Only catch-all events are unassigned; main-rule Syn stay.
% 96 PE hold-out runs: cut in 24, 24,724 events, 3,546 hand Syn (0.17% of hand Syn; the
% hand Syn gates took in part of the cloud, as in EN668 C021N21)
s = struct('applied', false, 'n', 0, 'cut_groups', [], 'groups', nan(0, 6));
F = info.features; ca = info.trace.catchall(:);
syn = class(:) == 2 & isfinite(F.GL2GL3) & isfinite(F.BL3) & isfinite(F.size);
m = syn & ~ca; k = syn & ca;
if sum(k) < G.min_n || sum(m) < G.min_n || ~isfield(info, 'syn_chl_trend') || numel(info.syn_chl_trend) ~= 2, return, end
st = rng; rng(G.seed, 'twister');
bt = info.syn_chl_trend; r = F.BL3 - (bt(1) + bt(2) * F.size);
mi = find(m); if numel(mi) > G.max_main, mi = mi(randperm(numel(mi), G.max_main)); end
fi = [find(k); mi]; md = [median(r(m)) median(F.GL2GL3(m))];
X = [r(fi) - md(1), F.GL2GL3(fi) - md(2)];
try
    g = fitgmdist(X, 3, 'Replicates', 3, 'RegularizationValue', 1e-3, 'Options', statset('MaxIter', 500));
catch
    rng(st); return
end
[~, h] = max(posterior(g, X), [], 2);
ahp = prctile(F.BL3_AH(m), 5); C = nan(3, 6);
for q = 1:3
    mq = fi(h == q);
    C(q, :) = [g.mu(q, :) mean(ca(mq)) mean(F.BL3_AH(mq) < ahp) numel(mq) sum(ca(mq))];
end
s.groups = C; % [chl below trend, dGL2:GL3, frac catch-all, frac poor chl shape, n fitted, n catch-all]
[~, j] = min(C(:, 1));
ok = @(c, t) c(1) <= t.max_r && c(2) >= t.min_dG && c(3) >= t.min_fca && c(4) >= t.min_ahlo;
if ok(C(j, :), G)
    cut = j;
    [~, jm] = max(C(:, 5) - C(:, 6)); % the group holding most main-rule Syn
    for q = setdiff(1:3, [j jm])
        if C(q, 1) < C(jm, 1) && ok(C(q, :), G.second), cut = [cut q]; end %#ok<AGROW>
    end
    % every catch-all Syn (not only the fitted ones) by its most likely group
    kk = find(k); [~, hk] = max(posterior(g, [r(kk) - md(1), F.GL2GL3(kk) - md(2)]), [], 2);
    rm = kk(ismember(hk, cut)); class(rm) = 0;
    s.applied = true; s.n = numel(rm); s.cut_groups = cut;
end
rng(st);
end


function [class, s] = euk_pe_band(class, F, eb, dc, ing)
% Euk PE:chl groups between density valleys; in narrow upper groups that continue below the
% detritus cut, events with Syn-like BL2 for their BL3 are unassigned (see the call)
s = struct('n', 0, 'cont', [], 'modes', []);
ing = ing(:); E = ing & class(:) == 1 & isfinite(F.PEchl) & isfinite(F.chlSSC) & isfinite(F.size);
if sum(E) < eb.min_n, return, end
g = -3.5:0.02:1.5; f = ksdensity(double(F.PEchl(E)), g, 'Bandwidth', eb.bw);
pk = find(f(2:end-1) >= f(1:end-2) & f(2:end-1) > f(3:end)) + 1; pk = pk(f(pk) > eb.min_peak * max(f));
if numel(pk) < 2, return, end
keep = pk(1);
for j = 2:numel(pk)
    a = keep(end); fv = min(f(a:pk(j)));
    if fv < eb.valley * min(f(a), f(pk(j))), keep(end + 1) = pk(j); elseif f(pk(j)) > f(a), keep(end) = pk(j); end %#ok<AGROW>
end
s.modes = g(keep);
if numel(keep) < 2, return, end
bnd = zeros(1, numel(keep) - 1);
for j = 1:numel(keep) - 1, [~, iv] = min(f(keep(j):keep(j + 1))); bnd(j) = g(keep(j) + iv - 1); end
ed = [-Inf bnd Inf]; un = ing & class(:) == 0 & isfinite(F.PEchl) & F.chlSSC < dc & F.chlSSC >= dc - eb.dchl;
cut = false(size(class)); s.cont = NaN(1, numel(keep));
for j = 2:numel(keep)
    G = E & F.PEchl >= ed(j) & F.PEchl < ed(j + 1);
    if sum(G) < eb.min_group || 1.4826 * mad(double(F.PEchl(G)), 1) > eb.max_sd, continue, end
    if median(F.size(G)) - median(F.size(E)) > eb.max_size_above, continue, end
    pr = quantile(F.PEchl(G), [.1 .9]); sr = quantile(F.size(G), [.05 .95]);
    s.cont(j) = sum(un & F.PEchl >= pr(1) & F.PEchl <= pr(2) & F.size >= sr(1) & F.size <= sr(2)) / sum(G);
    if s.cont(j) < eb.min_cont, continue, end
    K = E & ~G & isfinite(F.BL2); S = ing & class(:) == 2 & isfinite(F.BL2) & isfinite(F.BL3);
    if sum(K) < eb.min_group || sum(S) < eb.min_group, continue, end
    pk = polyfit(F.BL3(K), F.BL2(K), 1); ps = polyfit(F.BL3(S), F.BL2(S), 1);
    be = polyval(pk, F.BL3); fr = (F.BL2 - be) ./ (polyval(ps, F.BL3) - be);
    cut = cut | (G & fr >= eb.min_bl2);
end
class(cut) = 0; s.n = sum(cut);
end

function [class, s] = euk_gl3_excess(class, F, p, ing)
% Euks above the Euk GL2-vs-BL3 line that are GL3-rich (low GL2:GL3) at low chl are unassigned
s = struct('n', 0, 't', NaN, 'dG', NaN);
E = ing(:) & class(:) == 1 & isfinite(F.BL3) & isfinite(F.GL2) & isfinite(F.GL2GL3);
if sum(E) < p.min_n, return, end
Kb = E & F.BL3 > median(F.BL3(E)); q = polyfit(F.BL3(Kb), F.GL2(Kb), 1); r = F.GL2 - polyval(q, F.BL3);
for t = p.res_min:0.1:p.res_max
    U = E & r > t; if sum(U) < p.min_group, return, end
    K = E & ~U; dG = median(F.GL2GL3(U)) - median(F.GL2GL3(K));
    if dG <= -p.min_drop
        cut = U & F.GL2GL3 < median(F.GL2GL3(K)) - p.ev_drop & F.BL3 < median(F.BL3(K));
        class(cut) = 0; s = struct('n', sum(cut), 't', t, 'dG', dG); return
    end
end
end
