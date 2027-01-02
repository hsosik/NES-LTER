function cfg = discrete_config()
% function cfg = discrete_config()
% classifier_config with the changes needed for preserved (discrete) samples.
% Preserved cells on the bead-normalized scale, relative to live cells from
% the same water (preservation_shift, 6 cruises, Nov 2026):
%   Euk: green/yellow autofluorescence; GL2 +1.3 to +1.65, BL2 +0.5 to +0.8,
%        BL1 +0.15 to +0.8, chl ~0, size -0.02 to -0.1, so PE:chl ~ -2.05
%        (5-95%: -2.56 to -1.42) instead of ~ -3.5
%   Syn: PE:chl +0.15 to +0.27 (median ~ +0.10), size -0.04 to -0.07, spectral
%        ratios within 0.09
%   Pro: size -0.06 to -0.21, chl -0.03 to -0.07, GL2 +0.2 to +0.4
% Hand-gated events, CHL and pro runs from 12 cruises (examine_discrete_events):
%   PE euk PE:chl 5-95% -1.15 to -0.20, GL2 0.42 to 1.54; Euk GL2 95% 0.29
%
% Nov 2026, discrete-sample classifier development

cfg = classifier_config();
cfg.sig.class13.on = false; %class 13 (very-low-PE Euks) is live-only: not tested on preserved runs
cfg.sig.greenloss.on = false;     %green-laser signal-loss rule (assign_class_v2 step 27) is live only: preserved runs have blue-only events of their own (not checked for this loss)
cfg.sig.long_pulse.on = false;  %long-pulse Euk flag (flag 10) is live only: preserved pulse shapes not checked
cfg.sig.large_euk.on = false;  %large-cell rescue (assign_class_v2 large_euk) is live only: preserved runs not checked
%class 12 (high side-scatter nano-Euks) stays on: preserved CHL runs show the same blob (AR77 C18N06, EN727 C06N06; user call 17 Dec 2026)
cfg.sig.euk_gap_mid_cluster = false; %Euk chl-gap mid-cluster test (assign_class_v2) is live only: validated on underway runs (EN617, EN644, HRS2303), not on preserved runs
cfg.sig.sybr_comp.on = true; %SYBR carryover correction for the crypto split and BL2-based PE (step 31; README "Preserved runs: SYBR carryover")
cfg.sig.crypto_abs.on_split = false; cfg.sig.crypto_abs.on_spec = false; %step 32 is live-only: preserved crypto spectra are shifted (preservation, SYBR carryover; step 31 handles them)
cfg.sig.crypto_join_pechl.on = true; cfg.sig.crypto_red_valley.nodip_valid = true; cfg.sig.crypto_min_chl_above_syn = 0.5; cfg.sig.crypto_syn_clump.on = true; %step 41 (Dec 2026): preserved crypto fixes; 104-run check on bbc5215: hand LowP/HighP agreement 7,234 -> 7,473, 33 runs better, 7 worse (<= 3 events)
cfg.sig.crypto_euk5_spec.on = true; cfg.sig.crypto_euk5_spec.fallback = true; %step 42: Euk with Syn below the crypto median BL2:GL3 + 0.35 (else the Syn median - 0.35) -> crypto
cfg.sig.crypto_size_outlier.on = false; %step 39 is live-only (not tested on preserved runs; step 40 is off with crypto_abs.on_split)
% PE detected: above the preserved Euks' autofluorescence (Euk 95th percentile -1.42,
% PE euk 5th -1.15); live -2.2
cfg.sig.pe_min_PEchl = -1.3;      %fallback; assign_class_discrete sets it per file from the Euk mode:
cfg.sig.euk_af_above_mode = 0.75;  %... cut = Euk PE:chl mode + this (Euk 5-95% spread -0.5 to +0.6 about the mode)
cfg.sig.euk_af_min_peak = 0.1;     %... mode = lowest KDE peak of cell-like PE:chl at least this fraction of the highest ...
cfg.sig.euk_af_max_mode = -0.8;    %... and below this (Syn ~ +0.1, PE euks -1.15 to -0.2 sit above Euks)
cfg.sig.euk_af_min_n = 200;        %... with at least this many cell-like events
cfg.sig.euk_af_min_size = -1.0;    %... pro and PE runs: among events larger than this (SSC; Pro -1.3 to -1.8, Syn ~ -1.3), all cell-like events if no mode there
% PE euks bright in PE: above preserved Euk GL2 (95th percentile 0.29); live -1
cfg.sig.peeuk_min_GL2 = 0.35;
% crypto low-PE/high-PE split as live (27 Nov 2026): without the GL2-saturated events the preserved
% spectra show the same red (-0.91) and main (-0.61 to -0.64) groups; the per-file PE fit
% split AR77's main group by PE
% Autofluorescent non-cell particles: preserved samples have a cloud with PE:chl
% ~ -1 and little chl for their size (chl:size ~ 0.3), which v2 named Syn
% (EN715 C10N02, EN661 C14N07); with that "Syn" as the file's reference the
% real Euks then failed the Euk-vs-Syn size rule. Hand-gated Syn and Euks have
% chl:size above ~1.0 (5th percentile); Pro has its own SD-based exception. Live 0.04
cfg.sig.detritus_max_chlSSC = 0.6;
cfg.sig.syn_comp_size_cap = true; %preserved: Syn-spectrum components larger than syn_comp_cap_size (classifier_config, 0) are crypto-type PE, not Syn (EN608 01Feb2018(2) C030N09 PE); PE runs only (assign_class_discrete)
cfg.sig.syn_rescue_pe_edge = 0.8; %preserved (0.5 and 0.8 identical on the test bed; 0.8 cuts EN608 C030N09/N05 false Syn 153/281 -> 22/19): rare-Syn rescue seeds only events with GL2 this far above the GL2 trigger edge, when GL2 triggers (EN608 C030N09: hand Syn 1.3+ above, trigger pile within 0.4); not yet tested on live OR-trigger files
cfg.sig.peeuk_cluster.claim_unassigned = true; cfg.sig.peeuk_cluster.claim_dPEchl = 0.5; cfg.sig.peeuk_cluster.claim_dsize = 0.3; cfg.sig.peeuk_cluster.claim_dchl = 0.5; %unassigned events with the class-6 spectrum join an accepted class-6 cluster, exempt from the detritus cut (EN608 C030N09, Dec 2026)
cfg.sig.peeuk_cluster.claim_window = true; %step 36 (Dec 2026): unassigned events also join an accepted class-6 cluster inside its own GL2:GL3 window (the Syn 99th percentile can sit above it: EN608 01Feb2018(2) C030N05 PE)
cfg.sig.crypto_euk_dB = 0.3; %step 37 (Dec 2026): crypto-type spectrum at least 0.3 below the clear large Euks' BL2:GL3 (EN644 C17N10 bridge events); held-out: 345 removed, 12 hand LowP/HighP, agreement 5,428 -> 5,420
cfg.sig.peeuk_cluster.claim_pe_sym = true; %step 46 (1 Jan 2027): class-6 claims also at most claim_dPEchl above the cluster PE:chl (AT46 C17N02: 4 of 8 small claims far above the cluster)
cfg.sig.crypto_euk_spec = struct('on', true, 'min_n', 3, 'margin', 0, 'max_dPEchl', 1.2, 'to_class', 6); %step 50 (1 Jan 2027; user picks): a crypto group (class 3 or 4, at least min_n unsaturated events) with median GL2:GL3 at or above the Euk median + margin and median PE:chl less than max_dPEchl above the Euks has the class-6 signature, not crypto: to_class. SR1812 C025N13, C041N12 (user: crypto should be Euk); EN617 cast 12 14-29 m class 6 GL2:GL3 +0.05 to +0.15 vs cryptos -0.43 to -0.69. GL2-saturated events stay crypto. 0 NES-LTER held-out cryptos move
cfg.sig.peeuk_cluster.seed_catchall = true; %no class-5 cluster: try the class-6 cluster test on catch-all Euks with the class-6 spectrum (EN608 01Feb2018(2) C030N05 PE: 2 Euk-with-Syn events, 189 class-6-type events as plain Euk; user call class 6, 14 Dec 2026)
cfg.sig.catchall_euk_floor_sd = 3; %catch-all Euk chl floor no lower than main-rule Euks' median residual minus 3 robust SDs (EN608 C015N03 PE: 30 slab events put the 1st percentile at -1.13; live: field absent, unchanged)
cfg.sig.catchall_euk_pechl_sd = 4; %catch-all Euks below the main Euks' median chl need PE:chl within 4 robust SDs above the main Euks' median (EN608 C015N03 PE: PE-triggered slab at PE:chl -0.9 vs Euks -2.0); live: field absent, unchanged
cfg.sig.wrapper_min_syn_n = 20;   %assign_class_discrete: Syn needed for the wrapper steps that use the run's Syn (else step skipped); their Syn size is v2's Syn reference (info.rule_ref.syn_size)
cfg.sig.euksyn_pe_shift = true;   %Euk with Syn with a PE spectrum above every Syn -> class 6 (Euk, PE raised by preservation), event by event (AR38 C05N11/C05N09, EN617 C35N02)
cfg.sig.peeuk_spill_local.on = false; %step 43 is live only (untested on preserved runs; euksyn_need_pe covers bright spillover Euks here)
cfg.sig.euksyn_need_pe = true;    %Euk with Syn needs PE above the run's Euk autofluorescence (has_pe); else Euk (TN368 15N24(1) PE: 20 bright Euks, chl spillover just above the spill floor)
cfg.sig.detritus_max_chlSSC_pro = 0.04; %Pro only (assign_class_v2, class_rules); every other class keeps 0.6 in Pro runs too (classifier review step 3)
% Pro brightness limit: hand-gated preserved Pro BL3 5-95% -1.42 to +0.26 (live rule
% "dimmer than -0.3"); in CHL runs the chl trigger edge is ~ -0.45, so -0.3 left
% almost no room for a visible Pro cluster. Syn are kept out by their PE (named first)
cfg.sig.pro_max_BL3 = 0.3;
% large, bright Pro (assign_class_discrete large_pro): per-file 2-group split of the
% small no-PE Euks; hand Pro vs Euk at size -1.3 to -0.6: chl:size 1.09 vs 1.70,
% GL2:GL3 -0.10 vs 0.34
cfg.sig.lp_size_above_syn = 0.6;  %candidates smaller than Syn + this ...
cfg.sig.lp_max_BL3 = 1.0;         %... and dimmer than this (hand Pro BL3 99th percentile 0.74)
cfg.sig.lp_min_n = 100;           %... at least this many
cfg.sig.lp_min_d_chlSSC = 0.3;    %Pro group lower in chl:size by at least this ...
cfg.sig.lp_min_d_GL2GL3 = 0.15;   %... and in GL2:GL3 by at least this ...
cfg.sig.lp_min_sep = 2.3;         %... groups this many of the low group's SDs apart (Mahalanobis) ...
cfg.sig.lp_min_gmm_n = 100;       %... group-fit Pro at least this many events (the fixed-boundary route keeps lp_min_group_n)
% (Dec 2026, was 0.2 / 2.5 / 50: AR92 C12N02 CHL, 375 hand Pro, sat on both edges, dG 0.187-0.24 and
% sep 2.49-2.78 by random start and chl fill, so its Pro came and went. Across 20 starts in the
% held-out CHL/pro runs, false low groups reach sep 2.11 (EN617 C13N18, dG <= 0.15) or are thin
% GL2:GL3 tails of 45-97 events under the Syn/Euk cloud (HB1907 C01N05 2.46, AR61B C05N06 2.84,
% no hand Pro); real large-Pro groups have 185-2320. Held-out: 7 runs change, all toward the hand
% gates (C12N02 0 -> 260 Pro, agreement 0.75 -> 0.84; six runs lose 45-88 false Pro))
cfg.sig.lp_min_group_n = 50;      %... Pro group at least this many events
cfg.sig.lp_min_chlSSC = 0.6;      %... and its mean chl:size at least this (large-Pro groups 0.78-1.18; a detritus-like group at 0.3 in EN655 C15N09)
cfg.sig.lp_fit_above_floor = true; %... and events below lp_min_chlSSC are left out of the fit (EN687 pro_C05N08: with them the lowest group was detritus or detritus with Pro, by the random start)
% Pro runs where the group fit fails (Pro outnumber Euks): fixed discriminant,
% Pro side if score = a*chlSSC + b*GL2GL3 + c > 0 (hand-gated Pro vs Euk, dcfg6 events)
cfg.sig.lp_lda = [-7.080 -4.316 9.189];
cfg.sig.lp_comp_min_score = 0.5;  %v2 Euk components with their mean this far on the Pro side of lp_lda (small, dim) become Pro (Inf: off; EN720 C07N02 CHL deep Pro comp 0.65)
cfg.sig.lp_comp_min_chlSSC = 1.0; %... and their mean chl:size at least this (deep Pro comps 1.21-1.24, debris comps 0.71-0.81)
cfg.sig.lp_comp_min_weight = 0.08; %... and their mixture weight at least this (deep Pro 0.11, 0.46; surface Euk/particle comps 0.024-0.051)
cfg.sig.lp_comp_sib_tol = 0.3;   %... plus Euk comps within this of a converted comp in size, BL3 and PE:chl (split deep Pro, HB1907 C04N02); Inf = off
cfg.sig.lp_comp_take_prolike = true; %... the converted comps also take v2's unassigned Pro-like small Euks (euk_prolike) in them (HB1907 C04N02 CHL)
cfg.sig.lp_sib_after_large = true;   %... and after an accepted large_pro fit, Euk comps within lp_comp_sib_tol of a mostly-Pro comp become Pro
cfg.sig.pro_floor.on = true;              %drop a trigger-floor cluster called Pro beside the real Pro (assign_class_discrete):
cfg.sig.pro_floor.max_above_edge = 0.3;   %... floor peak of auto Pro BL3 within this of the BL3 edge ...
cfg.sig.pro_floor.min_sep = 0.3;          %... a second peak at least this above it ...
cfg.sig.pro_floor.min_peak = 20;          %... both peaks at least this many events per 0.05 bin ...
cfg.sig.pro_floor.pool = true;            %... found on Pro plus unassigned no-PE pool events at Pro size, not on Pro alone (EN688 pro_hi C01N21)
cfg.sig.pro_floor.max_valley_ratio = 0.25;%... and the valley between below this x the smaller peak
cfg.sig.floor_syn.on = true;    %unassign low-chl Syn without Syn-like PE (assign_class_discrete; AR77 pro_C13N16 trigger-floor particles). Held-out sets: pro 0.8679 -> 0.8697 (9 runs better, 3 worse), CHL 0.9071 -> 0.9077 (22/2); PE ~0 with AR43 C05N24 -0.05, so not PE runs
cfg.sig.floor_syn.runtypes = {'pro' 'CHL'}; %... in these run types
cfg.sig.floor_syn.dchl = 0.8;   %... chl:size more than this below the run's Syn median ...
cfg.sig.floor_syn.dGL2 = 1.0;   %... and PE:chl below the Syn median or GL2 more than this below it
cfg.sig.floor_syn.ref_syn_ref = false; %(off: syn_junk_basins takes the AR29 junk) ... reference: the run's Syn reference (syn_ref, rule_ref.syn_GL2), not the median of all Syn, which sits in the junk where most "Syn" are faint particles (AR29 C10 N11 CHL: 535 of 545 removed; held-out 2a CHL/pro unchanged, 26 Dec 2026)
cfg.sig.floor_syn.min_syn = 50; %... in runs with at least this many Syn
cfg.sig.lp_lda_min_median = 2;  %... applied if the Pro-side events' median score is at least this
cfg.sig.lp_lda_dominant = [0.75 1.2]; %... or if at least this fraction of candidates is on the Pro side and their median at least this
cfg.sig.lp_lda_min_n_dominant = 30; %... and at least this many on the Pro side (lp_min_group_n 50 before discrete 2026-12-20a; EN688 C10N17 pro: 44 events, the paired CHL run's group fit takes 166)
cfg.sig.lp_extend_p = 0.99;        %large_pro_lda: Pro extended to candidates within this chi2 quantile of the picked Pro's spread (Inf: off)
cfg.sig.euk_chl_in_v2 = false;        %the cut is applied here after the discrete Pro steps, not inside assign_class_v2
cfg.sig.euk_chl.pile_gate = false;    %per-run Euk chl:size cut (euk_chl_cut, settings as classifier_config) without the live trigger-pile gate
cfg.sig.pro_in_euk_runs = false;      %v2 Pro at the chl edge in runs without Pro settings: off, Pro in CHL runs is assigned here (pro_in_chl_runs)
cfg.sig.dim_euk_class = false;        %v2 class 10 (small, low chl:size Euk-like cells): off until tested on the preserved hand gates
cfg.sig.nope.pro_max_size_rel_syn = 0.05; %no-PE density rules: preserved Pro basin peak may be as large as Syn (EN655 C15N09: Pro -1.25, Syn -1.24)
cfg.sig.nope.lp_min_peak = 0.15;       %sparse large Pro well above the trigger may take the large-Pro route with a peak down to this (TN368 (7) pro C108N14, peak 0.22; assign_class_v2)
cfg.sig.nope.sub_min_share = 0.02;    %Pro sub-basins must hold at least this fraction of the no-PE pool (AR29 noise-cloud peaks 0.05-0.34%; real Pro sub-basins 16-23%; discrete 2026-12-29c)
cfg.sig.lp_pile_test = true;          %large-Pro group fit: the group must pass the basin route's trigger-pile test (AR29 C11N13/C56N6 trigger strips; discrete 2026-12-29c)
cfg.sig.lp_min_dsyn = -0.3;           %large-Pro group fit: group mean size at least this relative to the Syn size (EN608 settings_C019N09(1): -0.49 false; real groups -0.25..+0.46)
cfg.sig.nope.lp_route = true;          %no-PE density rules: compact basins too large for the Pro size rules are Pro on the Pro side of lp_lda (deep large Pro, HB1907 C04N02)
cfg.sig.nope.lp_rel = struct('w', [-6.449 -6.053], 'b', -4.666, 'min_syn_n', 100, 'min_syn_chlSSC', 1.5, 'max_dchlSSC', -0.3, 'min_dsize', -0.9); %large-Pro basin scored on chl:size and GL2:GL3 relative to Syn where Syn are well measured (TN368 CHL runs C59N12/C26N10/C67N09 Pro; C72N11 size guard)
cfg.sig.cryptokeep = struct('on', true, 'PEchl_above_euk', 0.5);  %events v2 had as crypto before its event-level PE test keep it with a crypto spectrum, size > Syn + peeuk_size_above_syn and PE:chl this far above the clear Euks (assign_class_discrete; EN649 C21N18)
cfg.sig.lowpe_crypto = struct('on', true, 'min_n', 100, 'min_rejected_frac', 0.8, 'size_above_syn', 1.0, 'PEchl_above_euk', 0.5, 'PEchl_below_syn', 0.5, 'chlSSC_below_euk', 0.4, 'max_sd_size', 0.35, 'max_sd_PEchl', 0.35);  %Syn-named components the Syn check rejected that are low-PE crypto (assign_class_discrete; EN727 C20N02)
cfg.sig.euk_restore_margin = 0.5;  %v2 Pro-like small Euks back to Euk where the Pro-vs-Euk score (lp_lda) is below -this (Euk side, with a margin)
% Pro runs (assign_class_discrete pro_component_swap): Pro as large as Syn named Euk,
% dimmer groups (trigger floor, faint smear) named Pro (EN655 C15N09)
cfg.sig.pc_min_below_cand = 0.3;        %swap only if every component named Pro is at least this much dimmer (mean BL3) than the candidate
cfg.sig.pc_min_above_edge = 0.8;        %replacement component's mean BL3 at least this above the edge ...
cfg.sig.pc_max_size_above_syn = 0.15;   %... no larger than Syn + this ...
cfg.sig.pc_chlSSC_below_syn = [0.2 1.0]; %... chl:size this far below Syn's (min, max)
% PE-triggered runs (assign_class_discrete pe_syn_trim): a separate faint group below the Syn
% in chl at the PE trigger (EN617), set off by a density valley; the continuous dim Syn tail of
% the tuning cruises has no valley and is kept. (A fixed chl-below-trend cut was tried first
% and cut that real tail: EN687 C10N18 1.02 -> 0.66 of hand Syn.)
cfg.sig.pesyn_near_edge = 0.6;     %only Syn within this of the GL2 trigger edge are unassigned ...
cfg.sig.pesyn_gap_bw = 0.05;       %... KDE bandwidth of the Syn chl (BL3) density ...
cfg.sig.pesyn_gap_min_below = 0.3; %... lower peak at least this below the main Syn peak ...
cfg.sig.pesyn_gap_depth = 0.7;     %... valley under this fraction of the lower peak (Inf: off) ...
cfg.sig.pesyn_gap_min_n = 50;      %... and at least this many Syn below the valley
cfg.sig.pesyn_low_peak_max_above_band = 0.45; %... and the lower peak within this of the no-chl band (a peak further up is a second Syn population: AR43 C05N24, EN608 C014N09). 32 PE runs where the trim fires: 2 change, +1,017 hand Syn, +570 non-hand (dim-group) Syn
cfg.sig.pesyn_offline_resid = 0.2;  %... a lower group further up than that is unassigned whole when its median GL2 sits this far above the main Syn's PE-chl line (EN608 C014N09 0.32-0.42, not Syn: user call 31 Dec 2026; AR43 C05N24 -0.08-0.01, hand Syn, kept). 411 PE runs: only these two reach the test
cfg.sig.pe_catchall_group = struct('on', true, 'min_n', 30, 'max_main', 4000, 'seed', 11, ... %PE runs: catch-all Syn that form a separate low-chl particle group are unassigned (classifier step 25; assign_class_discrete pe_catchall_group): 3 groups fitted to catch-all + up to max_main main-rule Syn in [chl below the Syn chl-size trend, GL2:GL3]; the lowest is cut when its centre is at most max_r in chl and at least min_dG in GL2:GL3 (relative to the main-rule Syn), at least min_fca of it is catch-all and at least min_ahlo has chl area/height below the main-rule Syn 5th percentile ...
    'max_r', -0.6, 'min_dG', 0.12, 'min_fca', 0.8, 'min_ahlo', 0.4, ...
    'second', struct('max_r', -0.3, 'min_dG', 0.15, 'min_fca', 0.8, 'min_ahlo', 0.4)); %... and a group between it and the main Syn meeting 'second' (EN720 C16N19, EN617 C17N17: the cloud split in two). 96 PE hold-out runs: cut in 24, 3,546 hand Syn (0.17%)
cfg.sig.pe_trigger_band = struct('on', true, 'w', 0.05, 'ratio', 8, 'pe_tol', 0.5, 'size_win', [-0.8 0.6], 'min_band', 30); %PE runs: Syn within w of the GL2 trigger unassigned where non-Syn events on the Syn line there outnumber them by more than ratio (assign_class_discrete pe_trigger_band; EN617 C17N17, EN668 C002N17). 387 PE runs: 1,512 non-hand Syn removed, 25 hand Syn lost (hand-labelled scoring, Dec 2026)
% PE runs: Syn in the no-chl noise hill (pe_noise_basin.m, Dec 2026). 411 hand-labelled preserved
% PE runs: 9 runs, 4,574 non-hand Syn removed, 2,511 hand Syn (hand gates into the dip or hill,
% not Syn by user call 29 Dec 2026)
cfg.sig.pe_noise_basin = struct('on', true, 'grid', 0.02, 'bw', 0.07, 'merge', 0.95, 'floor', 0.05, ...
    'top', 2.2, 'band_tol', 0.25, 'min_below', 0.3, 'max_sad', 0.9, 'min_events', 200, 'min_n', 10, ...
    'pe_bin', 0.05, 'bin_min', 10, 'min_sep', 0.05, 'min_cover', 0.3, 'min_pos', 0.5, 'noise_dchl', 0.25);
cfg.sig.pe_catchall_syn_min_chlSSC = 0; %PE runs: v2 catch-all Syn with chl:size below this are unassigned (low-chl particle cloud near chl:size 0). A fixed cut beat cuts relative to the run's Syn core (core chl:size varies 0.73-2.27; the cloud does not): pe_catchall_cut_test, 94 PE runs; 0.1 removed ~45% more hand Syn for the same gain
% Pro in CHL runs (assign_class_discrete): assigned, with a lower-bound flag where
% the chl trigger cuts the Pro cluster (thresholds calibrated in calibrate_pro_chl)
cfg.sig.pro_in_chl_runs = true;
cfg.sig.pro_edge_band = 0.1;               %Pro this close to the chl trigger edge (log10) count as at the edge
cfg.sig.pro_edge_min_n = 400;  %(was 100: CHL runs with 127-364 Pro clear of the edge were wrong or surface: AR39B C6N14 227 vs Pro run 9602, EN688 C10N18 364 at 0.41x, AR92 C26N05 2.8 m 169, EN727 C10N08 127)              %fewer Pro than this: no completeness estimate, lower_bound true
cfg.sig.pro_lb_min_peak_above_edge = 0.3;  %lower bound if the Pro chl mode is closer than this to the edge ...
cfg.sig.pro_lb_max_frac_near_edge = 0.1;   %... or more than this fraction of Pro is at the edge
cfg.sig.pro_lowchl_max_frac = 0.2;   %Pro count uncertain (info.pro.uncertain) if Pro-like events left unassigned for low chl:size are more than this fraction of them plus the Pro (assign_class_discrete pro_completeness; EN687 pro_C10N10 0.43, C05N08 0.52; held-out runs whose hand Pro match (auto/hand 0.8-1.4) at most 0.14; 12 of the other 14 runs above 0.2 have no hand Pro)
% SYBR bacteria runs (assign_class_hbac); hand-gated SYBR runs, 6 cruises:
% bacteria chlx (BL3-BL1) 0.35 +- 0.14, pex (GL2-BL1) -0.52 +- 0.18, BL1-SSC >= ~0,
% SSC 5-95% -2.6 to -1.5; Syn PE:chl 5th percentile -0.77, Euk -1.95 to -1.2
cfg.hbac.stain_min = 0;          %stained: BL1 - SSC above this (unstained particles are larger, BL1 near floor)
cfg.hbac.core_max_SSC = -1.4;    %bacteria core for the spillover lines: smaller than this
cfg.hbac.bl1_edge_margin = 0.05; %above the BL1 trigger edge by this
cfg.hbac.min_core = 500;         %fewer core events: default offsets below
cfg.hbac.default_chlx = 0.35; cfg.hbac.default_pex = -0.52; cfg.hbac.default_sd = 0.15;
cfg.hbac.min_sd = 0.08;
cfg.hbac.phyto_sd = 4;           %chl or PE excess: this many robust SDs above the bacteria line ...
cfg.hbac.phyto_min = 0.4;        %... and at least this (log10)
cfg.hbac.syn_min_PEchl = -0.7;   %Syn-like PE:chl (hand Syn 1st percentile -0.49, 204 runs; was -0.9, which took in the
                                 %SYBR-spectrum particles at ~ -0.8: hbac_band_eval, Nov 2026)
cfg.hbac.syn_above_sybr = 0.4;   %Syn: PE:chl also at least this above the stained bacteria's (bacteria-cloud edge 0.2-0.9,
                                 %median 0.44, in EN627 C24N06; hand Syn ~1.0, 1st percentile 0.38; event test: 1% hand Syn lost)
cfg.hbac.syn_core_above_sybr = 0.8;   %Syn chl:size cut: from the run's Syn at least this above the bacteria's PE:chl ...
cfg.hbac.syn_core_min_n = 50;         %... if at least this many (else no cut) ...
cfg.hbac.syn_chlSSC_below_core = 0.5; %... Syn need chl:size above their median less this (EN627 C24N06 streak, chl:size 0.87 vs 1.69) ...
cfg.hbac.syn_gmm.on = true;         %per-run Syn / bacteria-edge split in [PE, chl] (assign_class_hbac); else the fixed Syn rules
cfg.hbac.syn_gmm.min_pexr = 0.3;    %... among events with PE this far above the SYBR spillover line ...
cfg.hbac.syn_gmm.min_n = 300;       %... at least this many ...
cfg.hbac.syn_gmm.max_fit = 20000;   %... fitted on at most this many (random subset), all assigned
cfg.hbac.syn_gmm.min_d_PE = 0.5;    %... groups' mean PE at least this far apart, else the fixed rules
cfg.hbac.syn_gmm.min_above_sybr = 0.2; %... its Syn also above the run's chl:size cut and this far above the bacteria's PE:chl (dim Syn ~0.3); rule Syn kept
cfg.hbac.syn_gmm.max_chl_below = 0.7;  %... Syn groups' mean chl (BL3) no more than this below the brightest-PE group's (EN688 C08N23 particle groups 0.79 and 0.93 below; dim real Syn groups 0.54-0.59 below in EN720 C16N06, AR39B C10N07, TN368 C49N12, which 0.5 cut)
cfg.hbac.syn_valley.on = true;            %junk streak under the Syn in GL2 (AR38 C04N08): among the run's Syn, the deepest GL2 valley (KDE ...
cfg.hbac.syn_valley.bw = 0.1;             %... bandwidth) ...
cfg.hbac.syn_valley.min_n = 30;           %... in runs with at least this many Syn ...
cfg.hbac.syn_valley.max_dip = 0.5;        %... clear: valley density / lower of the maxima either side below this ...
cfg.hbac.syn_valley.min_low = 20;         %... at least this many Syn below it ...
cfg.hbac.syn_valley.min_high = 20;        %... and above it (EN617 C02N16: ~13 bright events over the hand Syn cloud) ...
cfg.hbac.syn_valley.min_high_frac = 0.03; %... and at least this fraction of the number below (EN688 C12N23: 24 bright stragglers above 10,763, the 851 hand Syn below; junk runs 0.06-0.3) ...
cfg.hbac.syn_valley.max_low_chlSSC = 1.1; %... the lower group junk-like: median chl:size below this (junk 0.7-0.93, real dim Syn groups 1.2-1.45) ...
cfg.hbac.syn_valley.max_low_stain = 0.3;  %... and median stain (BL1 - SSC) below this (junk -0.5 to 0.16, EN617 C02N16 Syn 0.38): then those are unassigned
cfg.hbac.syn_tail.on = true;          %Syn groups (GMM components; all Syn where no fit) on the bacteria's PE tail are not Syn (EN688 C10N12):
cfg.hbac.syn_tail.max_pexr = 0.5;     %... median PE over the SYBR line (pex - op) below this (tail groups 0.32-0.49, real dim Syn 0.57) ...
cfg.hbac.syn_tail.max_chlxr = 0.1;    %... and median chl over it (chlx - oc) below this (tail -0.07 to 0.09, EN644 C19N18 dim Syn 0.18)
cfg.hbac.syn_tail.keep_pexr = 0.8;       %groups dropped whole keep their events with PE over the line at least this ... (EN688 C08N22: real Syn in a Pro-tail group)
cfg.hbac.syn_tail.keep_min_stain = 0;    %... and stain (BL1 - SSC) at least this ...
cfg.hbac.syn_tail.keep_min_chlSSC = 1.0; %... and chl:size at least this (unstained low-chl:size junk otherwise came back: EN688 C07N01, C04N09)
cfg.hbac.syn_tail.part_on = true;        %groups not dropped whole but with median PE over the line below part_max_pexr and chl below
cfg.hbac.syn_tail.part_max_pexr = 0.6;    %... part_max_chlxr lose only their events with PE over the line below part_drop_pexr (0.7 took 60% of EN617 C17N17's Syn, group at 0.70)
cfg.hbac.syn_tail.part_max_chlxr = 0.15;  %... (EN688 C12N24: real Syn mixed with the PE tail of 250,000 Pro/mL; 0.7/0.2 cost 0.67% of
cfg.hbac.syn_tail.part_drop_pexr = 0.7;   %... hand Syn and put 13 runs under half the PE count)
cfg.hbac.syn_bl1valley.on = true;            %junk under a BL1 valley among the run's Syn (EN688 C12N23): deepest valley (KDE ...
cfg.hbac.syn_bl1valley.bw = 0.05;             %... bandwidth, on ...
cfg.hbac.syn_bl1valley.grid = [-2.2 0.01 0.5]; %... this BL1 grid) in runs with at least ...
cfg.hbac.syn_bl1valley.min_n = 30;            %... this many Syn, with at least ...
cfg.hbac.syn_bl1valley.min_low = 20;          %... this many below ...
cfg.hbac.syn_bl1valley.min_high = 20;         %... and above (and ...
cfg.hbac.syn_bl1valley.min_high_frac = 0.03;  %... this fraction of the number below); clear: dip below ...
cfg.hbac.syn_bl1valley.max_dip = 0.6;         %... this; lower group dropped if its median PE over the SYBR line is below ...
cfg.hbac.syn_bl1valley.max_low_pexr = 1.6;    %... this (junk 1.1-1.4, PE-bright real Syn with low stain 2.4-3.0)
cfg.hbac.syn_min_SSC = -1.9;         %Syn no smaller than this (bacteria-edge events let in by the cap; hand Syn 1st percentile -1.73)
cfg.hbac.syn_chlSSC_cut_max = 1.1;    %... with the cut no higher than this (EN720 C07N02: bright Syn put it at 1.34, above a dim Syn group)
cfg.hbac.euk_below_sybr = 0.3;   %Euk: PE:chl at least this below the stained bacteria's (hand Euks 0.6-0.9 below; the
                                 %unstained-particle band sits on it, -0.14; 0.2 left its tail: AT46 C01N13 14x hand, 0.3 1.1x,
                                 %held-out Euk within 20% 0.40-0.43 -> 0.69-0.75); in between stays unassigned
cfg.hbac.euk_stained_min_chlx = 0.15;  %stained Euks (SYBR raises BL1, small chl excess): larger than bacteria, chl
cfg.hbac.euk_stained_below_sybr = 0.3; %excess above this and PE:chl at least this below the bacteria's (lost hand Euks
                                       %chl excess median 0.46, PE:chl -0.48 below)
cfg.hbac.euk_stained_pro.max_BL3 = 0.4;     %stained-rule Euks (left after the large-Pro step) with BL3 below this ...
cfg.hbac.euk_stained_pro.max_chlSSC = 1.15; %... and chl:size below this are the Pro / bacteria edge past bact_max_SSC: unassigned (EN688 C11N24, C04N20; 1.3 cut real EN687 small Euks)
cfg.hbac.picoeuk.on = true;          %small stained picoeuks below bact_max_SSC become Euk (after the Pro steps; unassigned or bacteria events)
cfg.hbac.picoeuk.min_SSC = -1.6;     %... with SSC above this (and at most bact_max_SSC)
cfg.hbac.picoeuk.min_chlx = 0.25;    %... chl over the SYBR line (BL3 - BL1 - core) above this
cfg.hbac.picoeuk.min_chlSSC = 1.4;   %... chl:size (BL3 - SSC) above this
cfg.hbac.picoeuk.min_stain = 0.7;    %... stain (BL1 - SSC) above this: bright large Pro sit at ~0.45
cfg.hbac.picoeuk.below_sybr = 0.3;   %... PE:chl at least this below the bacteria's
cfg.hbac.picoeuk.min_BL1 = -1.7;     %... BL1 above this
cfg.hbac.euk_lowchl.max_chlSSC = 1.2; %Euks (after the large-Pro step) with chl:size below this (was 1.0; EN688 C10N09 particle-cloud edge at 1.08; Dec 2026) ...
cfg.hbac.euk_lowchl.max_stain = 0;    %... and stain (BL1 - SSC) below this are particles: unassigned (EN661 C01N09 band, EN688 C04N15)
% large deep Pro named Euk (assign_class_hbac hbac_large_pro): Pro-like "Euks" become Pro where they
% dominate; hand Pro named Euk (deep runs): chl:size 1.10-1.30 (25-75%), BL3 0.01-0.19; hand Euks
% chl:size 1.58-1.92, BL3 0.72-1.33
cfg.hbac.lp.max_BL3 = 0.4;         %Pro-like: dimmer than this ...
cfg.hbac.lp.max_chlSSC = 1.5;      %... chl:size below this ...
cfg.hbac.lp.min_below_sybr = 0.3;  %... PE:chl at least this below the stained bacteria's (keeps the particle band out)
cfg.hbac.lp.min_n = 50;            %applied if at least this many ... (was 200, ratio 1.5: EN688 C12N17, C01N21 and 15 deep runs at 2-7x their CHL-run Euks stayed off; Dec 2026)
cfg.hbac.lp.min_ratio = 1.0;       %(was 1.5) ... and this many times the run's other Euks (was 2; counting stained ones only since Dec 2026: EN720 C08N09 at 1.96) ...
cfg.hbac.lp.min_frac_stained = 0.5; %... with at least this fraction of all candidates stained (min_n counts all)
cfg.hbac.lp.min_stain = -0.5;     %... stained: BL1 - SSC above this (median of the candidates in hand-Pro runs -0.11 to +0.25, unstained particle runs -0.60 to -0.84)
cfg.hbac.lp.stained_only = true;   %once on, only candidates stained above min_stain become Pro; the rest are unassigned (EN688 C10N19 tail; Dec 2026)
cfg.hbac.pro_max_SSC = -1.45;    %chl excess without Syn PE: Pro at or below this SSC, Euk above
cfg.hbac.pro_below_sybr = 0.3;   %Pro: PE:chl at least this below the stained bacteria's (no PE); the rest may be bacteria. Review step 3, 132 held-out SYBR runs: removes 9,834 events from Pro, 2 hand Pro (hand Pro 0.41-0.85 below)
cfg.hbac.pro_min_above_bl1_edge = 0.3; %Pro: BL1 at least this above the BL1 trigger edge (trigger-floor events have inflated BL3 - BL1; EN727 C11N14)
cfg.hbac.pro_streak.on = true;          %Pro streaks under the chl-excess cut (AR39B C06N20): Pro-coloured, stained, Pro-sized events off the BL1 floor ...
cfg.hbac.pro_streak.min_z = 2.5;        %... more than this many SDs above the bacteria's BL3 - BL1 line in BL1 ...
cfg.hbac.pro_streak.min_frac = 0.01;    %... in 0.05 BL1 bins where they are at least this fraction of the bacteria core ...
cfg.hbac.pro_streak.min_bg = 10;        %... and this many times the run's median fraction ...
cfg.hbac.pro_streak.min_n = 200;        %... at least this many in all
cfg.hbac.pro_ext.on = true;            %Pro below the chl-excess cut (EN720 C08N09: cut 0.57 above the core crosses the Pro streaks): stained, Pro-coloured events ...
cfg.hbac.pro_ext.min_above_core = 0.25; %... with BL3 - BL1 at least this above the bacteria core ...
cfg.hbac.pro_ext.k = 10;                %... become Pro if, of this many nearest Pro / bacteria in [BL1, BL3, SSC] ...
cfg.hbac.pro_ext.min_frac = 0.5;        %... at least this fraction are Pro ...
cfg.hbac.pro_ext.min_pro = 100;         %... in runs with at least this many Pro
cfg.hbac.syn_max_SSC = -0.8;     %Syn by chl excess alone: SSC below this (Syn 95th percentile -1.0)
cfg.hbac.bact_max_SSC = -1.2;    %bacteria no larger than this (SSC 95th percentile -1.5)
cfg.hbac.bact_floor.base = 0.15;  %bacteria: BL1 at least this above the BL1 trigger edge (trigger-floor noise pile, 0-0.15) ...
cfg.hbac.bact_floor.slope = 0.25; %... plus this per log SSC ...
cfg.hbac.bact_floor.knee = -2.3;  %... below this SSC (the pile reaches higher at small SSC); below the floor: unassigned
cfg.hbac.min_chlSSC = 0.6;       %chl excess needs chl:size above this (as detritus_max_chlSSC in phyto runs) ...
cfg.hbac.min_chlSSC_pro = 0.04;  %... or this for Pro-sized events
% HNA / LNA subtype of bacteria (9), info.bact_type (hbac_hna_split): cut on
% y = BL1 - slope * (SSC + 2) at the run's density valley, else a fixed cut.
% 200 + 175 held-out runs, 25 cruises (hbac_hna_test, Nov 2026): valley median
% -1.26 (5-95% -1.35 to -1.18); no clear valley mostly in summer surface samples
cfg.hbac.hna.slope = 0.35;        %HNA cloud rises with SSC (best slope per run 0.3-0.4)
cfg.hbac.hna.win = [-1.45 -1.10]; %valley search window in y (keeps off the trigger-edge band near BL1 -1.85)
cfg.hbac.hna.flank = 0.35;        %dip = valley density / lower of the maxima within this either side
cfg.hbac.hna.bw = 0.04;           %ksdensity bandwidth
cfg.hbac.hna.min_n = 2000;        %fewer bacteria: fixed cut
cfg.hbac.hna.max_dip = 0.9;       %valley used only if the dip is below this
cfg.hbac.hna.default_cut = -1.26; %fixed cut (median valley)
% Syn defaults (rare-Syn rescue, files without Syn): hand-gated preserved Syn
cfg.sig.syn_PEchl_default = 0.1;   %live -0.2
cfg.sig.syn_size_default = -1.29;  %live -1.24
cfg.sig.syn_BL3_default = 0.18;    %live 0.23 (median of 26 held-out preserved runs, Nov 2026)
cfg.sig.syn_GL2GL3_default = 0.37; %live 0.35
cfg.sig.syn_ref_group_max_GL2GL3 = 0.5; %Syn reference rebuilt from Syn-spectrum PE events when the Syn-named group's GL2:GL3 is above this: PE-only junk named Syn (AR29 C56N6 CHL 0.60 -> 306 Syn, sisters 283-292; Syn references 0.24-0.46 over 411 PE runs, Dec 2026)
cfg.sig.syn_ref_spec_valley = struct('on', true, 'bw', 0.08, 'span', 1.5, 'min_below', 0.3, 'max_valley', 0.5, 'low_sd', 3, 'streak', true, 'streak_edge', 0.15); %continuous Syn cloud: PE:chl centre from all reference Syn unless a valley separates a low cloud; bound median - 3 low-side SD; join the tail within 0.15 of the chl trigger (HB1907 C04N06)
% Syn types: preservation shifts the excitation ratio BL2-GL2 up by ~0.06 (1,100
% preserved CHL/PE runs, 13 cruises, vs live; output/syn_type_d): peaks B -0.13..-0.21
% (live -0.23), C +0.05..+0.09 (0.00), type A ~-0.43 (-0.48); troughs A/B -0.31..-0.37
% (-0.40), B/C -0.01..-0.07 (-0.10), C/D ~0.25 (0.19). The type-A brightness rule is
% kept (preserved Syn are ~0.3 brighter, so almost none fall short of it)
cfg.sig.syn_type_edges = cfg.sig.syn_type_edges + 0.06; %[-0.34 -0.04 0.25]
cfg.sig.syn_mix.mu0 = cfg.sig.syn_mix.mu0 + 0.06; %mixture type positions shifted the same way (band noise as live; preserved Syn are brighter)
% Dec 2026 redesign, preserved runs (test-bed variant t, 12 Dec 2026). Live-only parts off:
cfg.sig = rmfield(cfg.sig, {'euk_af_in_v2' 'syn_comp_low' 'euk_af_near_syn_mode'}); %the wrapper sets the Euk autofluorescence cut itself; live dim-Syn rescue
cfg.sig.nope = rmfield(cfg.sig.nope, {'pro_basin_only_chl_runs' 'pro_max_saddle_chl_runs'}); %live only: preserved CHL runs keep their Pro steps
cfg.sig.split = rmfield(cfg.sig.split, 'pe_pool_euk_unas'); %live only
cfg.sig.time_burst.gate_frac = 0.8; %preserved: junk bursts within the time gate (last 80% of acquisition; process_cruise tgf); 5 of ~9,000 sample runs (TN368 C50N24(1)/C66N24(2), HB1907 C02N06 just past the gate; EN644 C01N07, EN608 C014N22 mid-run), 13 Dec 2026
cfg.sig.slow_flow.act = false; cfg.sig.slow_flow.exclude_file_above = Inf; cfg.sig.slow_flow.sybr_max_AH = 1.5; %SYBR runs (hbac_flow_check): stained-event BL1 A/H per bin above this is slow (normal 1.01-1.10, 2,522 runs; no slow SYBR run to calibrate on, 24 Dec 2026); %slow-flow bins (assign_class_v2): measured and shown on the review page only; set on AR29 underway (Dec 2026), not yet checked on preserved runs
cfg.sig.split = rmfield(cfg.sig.split, 'peeuk_fit_max_above_floor'); %live PE euk fit fix
cfg.sig.euk_low = rmfield(cfg.sig.euk_low, 'max_share'); %live AR77 dim Euk branch
cfg.sig.euk_low.gl2gl3_test = true;   %low-chl Euk cloud also needs a red (particle-like) spectrum
cfg.sig.euk_low.no_trigger_floor = true; %runs without a BL3 trigger edge (PE runs): BL3 floor as the edge, no max_above_edge (AR28B PE C003N06: 206 low-cluster Euks; 26 Dec 2026)
cfg.sig.split.min_GL2 = -1.3;         %PE fit: GL2 above this where Pro are assigned (dim Pro cross the PE:chl cut; TN368 C38N24)
cfg.sig.split.detritus_basin_unas = true; %a non-Pro basin of 50+ events peaking below the detritus cut is the particle cloud: unassigned (EN727 C06N01)
cfg.sig.split.claim_fallback_euk = true;  %claimed events the Syn check rejects go back to Euk, not PE runs (EN706 C20N22)
cfg.sig.split.syn_claim_cut_chl = true; %near-cut Syn claim also in CHL runs (which assign Pro), not pro runs (HB1907 C04N06: 870 hand-Syn 'Pro'; discrete 2026-12-30a)
cfg.sig.split.syn_claim_cut_near = 0.4; cfg.sig.split.syn_claim_cut_band = 0.3; cfg.sig.split.syn_claim_cut_k = 2.5; cfg.sig.split.syn_claim_cut_gl2_above = 0.15; %PE cut within 0.4 below the Syn median: events up to 0.3 below the cut within 2.5 robust SD of the Syn size and chl join Syn, except within 0.15 of the GL2 trigger and in Pro runs (AR92 C21N19 PE; assign_class_v2 split)
cfg.sig.split.claim_pro_floor_p = 2; %split-mode Syn claims redirected to Pro only above the basin Pro BL3 2nd percentile; below it unassigned (AR38 C18N03 pro: 421 trigger-pile events, 1 hand Pro; discrete 2026-12-31e)
cfg.sig.syn_claim_valley = 0.5; %neither Syn claim takes events under a PE:chl valley below the Syn (density under this share of both sides' peaks), when not smaller or dimmer than the Syn: the top of a small-Euk cloud (EN617 C12N20 CHL, SR1812 18242_UW CHL / 18259_UW PE); NaN off
cfg.sig.euk_gap_cell_min_dsyn = -0.2; %the cell-cloud exemption (euk_gap_cell_max_fedge) does not hold when the events below the gap are this much smaller than Syn: trigger noise, not small Euks (EN608 C019N09 CHL -0.61/-0.78; EN617 cell clouds +0.21..+0.38); preserved only
cfg.sig.synpart_cap = struct('on', true, 'max_ratio', 2, 'min_syn', 20); %class 8 unassigned where it outnumbers Syn by more than max_ratio or Syn < min_syn (EN688 C03N01 CHL; assign_class_discrete)
cfg.sig.synpart_lowpe.on = false; %live-only switch of the class 8 chl-edge test (v2 2027-01-02b); preserved runs keep the chl-edge test, untested there
cfg.sig.claim_keep_syn = true; %CHL runs: claimed Syn that v2 gives Pro but keeps as Syn without the Pro claim stay Syn (EN688 C07N17; assign_class_discrete)
cfg.sig.syn_bottom = struct('on', true, 'trigger_below', 0.1, 'size_lo', 0.5, 'min_syn', 100); %Syn-cluster bottom below the PE:chl cut back to Syn where the cut is within trigger_below of the Syn mode (EN688 C01N24, EN706 C09N19; assign_class_discrete)
cfg.sig.synpart_b2g = struct('on', true, 'margin', 0.1, 'min_above', 0.2, 'sat_tol', 0.05, 'min_syn', 20); %classes 5/8/11 with BL2-GL2 above the Syn p99 (>= median + min_above) + margin unassigned, GL2-saturated exempt (EN668 C001N01; assign_class_discrete)
cfg.sig.euk_mid_pe = struct('on', true, 'runtypes', {{'CHL', 'PE'}}, 'K', 3, 'min_n', 300, 'min_dmu', 0.6, 'max_dchlSSC', -0.18, 'max_sd', 0.15, 'w', [0.03 0.5], 'max_syn_above', 1.2, 'max_gl2_above', 0.2); %highest-PE:chl group of a 3-group fit to Euk [chl:size, PE:chl]: narrow, lower chl:size, near Syn, PE (GL2) no brighter than the other Euks + 0.2 -> unassigned (EN655 C01N11/C07N13, EN668 C001N15 PE; assign_class_discrete)
cfg.sig.gate_only = true; %classify only the counted events (time gate, no burst/slow-flow/gap bins): assign_class_discrete gate_only, time_drop.m (dev 30 Dec 2026)
cfg.sig.time_drop = false; %preserved: the wrapper drops the events itself (gate_only), with the time gate
cfg.sig.euk_pe_band = struct('on', true, 'runtypes', {{'CHL', 'PE'}}, 'min_n', 100, 'bw', 0.05, 'min_peak', 0.01, 'valley', 0.6, 'min_group', 20, 'max_sd', 0.15, 'dchl', 0.6, 'min_cont', 0.2, 'max_size_above', 1.0, 'min_bl2', 0.6); %Euks in a narrow upper PE:chl group (density valleys) that continues below the detritus cut (>= min_cont x its size in unassigned events) with BL2 >= min_bl2 of the way from the Euk to the Syn BL2-vs-BL3 line -> unassigned; real higher-PE Euk lines sit <= 0.4 (EN655 C07N13, EN668 C007N04; assign_class_discrete)
cfg.sig.euk_gl3_excess = struct('on', true, 'runtypes', {{'CHL', 'PE'}}, 'min_n', 100, 'min_group', 20, 'res_min', 0.4, 'res_max', 1.2, 'min_drop', 0.15, 'ev_drop', 0.10); %GL3-rich (low GL2:GL3) line above the Euk GL2-vs-BL3 line, below the Euk median chl, unassigned (EN655 C03N19, EN668 C007N04; discrete 2027-01-01b)
cfg.sig.split.refit_min_chlSSC = 0.2; %Syn reference above syn_comp_cap_size: refit the PE GMM without events at chl:size <= this (detritus), kept only if Syn then sits at Syn size (EN608 C030N09 CHL; assign_class_discrete)
cfg.sig.nope.pro_trigger_band = 0.2; %a dominant no-PE basin failing the chl-spread test is measured again without events within this of the BL3 trigger; if it passes, it is Pro and those trigger-band events are unassigned (0: off; EN688 (1) pro_hi C07N23/C05N23/C05N24; assign_class_v2)
cfg.sig.nope.pro_strip_ratio = 1.5;  %... and the same band is unassigned where it holds more than this x what a Gaussian Pro cluster of chl SD nope.pro_strip_sd puts there (a pile on the trigger, not the Pro tail; EN688 pro_hi C02N22 2.0, C08N22 1.7; EN720 pro C19N15 0.85, a skewed tail)
cfg.sig.nope.pro_strip_sd = 0.3;      %... SD of that reference cluster: the Pro chl-spread limit (nope.pro_max_sd_chl)
cfg.sig.nope.below_pool_min_chlSSC = 0; %below-pool Pro rescue only at chl:size >= this (EN688 pro_hi C01N24/C01N23 wedge at -0.15)
cfg.sig.nope.noise_max_GL2GL3 = 0.1;  %noise basins: non-Pro basins with median GL2:GL3 below this ...
cfg.sig.nope.noise_max_above_edge = 0.4; %... peaking less than this above the chl trigger are unassigned
cfg.sig.prolike_off_pe = true;        %no Pro-like Euk cut in PE runs
cfg.sig.lp_skip_if_basin = true;      %no large-Pro fit when a Pro basin is found
cfg.sig.lp_pool_abs_pe = true;        %large-Pro pool: no PE by v2's GL2 test, not the PE:chl cut; only where the step finds Pro without it (AR92 C20N12; EN644 C08N10 noise)
cfg.sig.catchall_syn_min_above_band = 0.2; %catch-all Syn at least this above the no-chl band ...
cfg.sig.catchall_syn_band_pe_only = true;  %... in PE runs only (the wrapper drops it elsewhere; EN720 C16N19(1) dim Syn)
cfg.sig.catchall_skip_det_comp = true;     %detritus-component events out of the catch-all, CHL runs only (the wrapper turns it off elsewhere; EN655 C10N13)
cfg.sig.syn_comp_nonpe = struct('max_dPEchl', 0.3, 'min_GL2_above_floor', 0.5); %Pro and CHL runs: Syn-spectrum components below the detritus cut are Syn (EN706 C10N07 dim Syn)
cfg.sig.syn_lowcloud = struct('on', true, 'bw', 0.08, 'span', 2, 'peak_win', 0.3, 'min_below', 0.3, 'max_valley', 0.5, 'max_GL2GL3', 0.5); %Syn-named low-PE:chl cloud with a non-Syn spectrum (GL2:GL3 median above this): Syn bound at the valley above it (SR1812 small Euks, Jan 2027)
end
