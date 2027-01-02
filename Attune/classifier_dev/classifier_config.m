function cfg = classifier_config()
% function cfg = classifier_config()
% Settings shared by all cruises for the prototype classifier.
% Nothing here should need to change between cruises.
%
% Nov 2026, classifier redesign prototype

cfg.chans = {'FSC' 'SSC' 'GL1' 'BL1' 'BL2' 'BL3' 'GL2' 'GL3' 'GL4'};
% detector response signal ~ hv^k, from bead checks at two settings (2026_settings_evaluation,
% Sep 2026): SSC 220<->260 8.55, GL1 180<->220 8.55, BL2/BL3/GL4 8.4-8.5, FSC 250<->280 2.1
% (FSC barely responds to hv). The 2019/20 SSC/GL1 sweep agrees (8.3-8.7 between 180 and 260 V)
% but the response steepens with hv (local k ~6.5 at 150 V), so k holds only near the hv used at sea.
cfg.k = struct('FSC', 2.1, 'SSC', 8.5, 'GL1', 8.5, 'BL1', 8.5, 'BL2', 8.5, 'BL3', 8.5, 'GL2', 8.5, 'GL3', 8.5, 'GL4', 8.5);
% which FCB bead population (1 = 0.5, 2 = 1, 3 = 6 um) is on scale in each channel
% (SSC: 1 um; 0.5 and 1 um are equally repeatable, run-to-run SD 0.005 log10, and
% sit a constant 0.84 log10 apart across cruises; thresholds below moved from the 0.5 um scale)
% GL3: 0.5 um (was 6 um until Dec 2026). GL3 enters only the spectral ratios GL2:GL3 and
% BL2:GL3, whose other channel is on the 0.5 um bead too, so the same bead now normalizes
% both and the 0.5-to-6 um bead brightness ratio (0.07-0.22 log10 between cruises) no longer
% moves them. Over 43 FCB cruises the 0.5 um GL3 peak passes QC more often (743 vs 683 of
% 769 runs) and repeats better within a cruise (SD 0.004 vs 0.010); cruise medians of Syn
% GL2:GL3 group more tightly by season (between-cruise SD 0.028 vs 0.035)
cfg.bead_pop = struct('FSC', 2, 'SSC', 2, 'GL1', 2, 'BL1', 2, 'BL2', 1, 'BL3', 2, 'GL2', 1, 'GL3', 1, 'GL4', 1);
% constant added to a channel's bead reference (log10, bead_reference) to keep it on the scale
% the thresholds were tuned on: GL3 +0.138 = median 6 um minus 0.5 um GL3 peak over the 43 FCB
% cruises, so normalized GL3 stays on the former 6 um scale on average
cfg.bead_offset = struct('GL3', 0.138);
cfg.preserved_bead_day_window = 1; %preserved runs on a day with no lab bead run use the nearest day's lab runs within this many days (discrete_bead_reference; 0 = skip those runs)
cfg.bead_window_days = 1.5;
% size merge (assign_class_v2): GL1 is side scatter through the OD2 filter on these
% cruises (p.OD2setting = 'GL1'); switch to it above this GL1 level, averaging with
% SSC in between. GL1 is on the 1 um bead scale (bead_pop above) so that it is
% equivalent to SSC. The window is in 1 um bead units (GL1-H / bead GL1-H), not raw
% counts, so it stays where both channels are linear when voltages change: GL1 reads
% high below ~10^2 raw (OD2 low-signal excess), SSC compresses above ~10^5.2 (220 V)
% to ~10^5.6 (240 V). 0.5-2x bead is linear on both at SSC/GL1 220/220 (all cruises
% to 2026; raw GL1 ~560-2200, close to the earlier 500-1000 counts) and 240/180
% (AR104). Nov 2026, classifier_dev/pt_transfer/README.md
% Callers set this per cruise: strcmpi(attune_config(cruise).OD2, 'GL1') (false before
% Aug 2019, when OD2 sat on SSC or nowhere); assign_class_v2 also skips the merge when GL1
% is not in the file or ref.OD2 (cfg.cruise set) is not 'GL1'. Optional cfg.cruise
% lets bead_reference record the OD2 placement in ref.
cfg.gl1_is_od2_scatter = true;
cfg.gl1_merge_bead = [0.5 2];
cfg.floor_raw = 10; %raw values below this are treated as not detected

% pigment signatures in bead-relative log10 units (from AR92 summer and EN727 winter, Nov 2026)
cfg.sig.chl_min = -2;              %minimum BL3 to consider an event
cfg.sig.trigger_margin = 0;        %log10 above a fluorescence trigger level (0: count down to the edge, as the old method; was 0.05)
cfg.sig.pe_min_PEchl = -2.2;       %PE detected: GL2-BL3 above this ...
cfg.sig.pe_min_GL2 = -1.8;         %... and GL2 clear of its noise floor (~-2.4)
cfg.sig.syn_min_GL2GL3 = 0.15;     %Syn ~ +0.33, cryptophyte PE ~ -0.1
cfg.sig.detritus_max_chlSSC = 0.04;%Syn and Euks sit at +1.2 to +1.7
cfg.sig.detritus_max_chlSSC_pro = 0.04; %Pro's detritus cut (the same live; preserved Pro sit lower, discrete_config)
cfg.sig.peeuk_min_GL2 = -1;        %PE euks are bright in PE ...
cfg.sig.peeuk_size_above_syn = 0.6;%... larger than the file's Syn ...
cfg.sig.peeuk_PEchl_below_syn = 0.5;%... with less PE per chl than Syn ...
cfg.sig.peeuk_max_GL2GL3 = 0.1;    %... or a cryptophyte-type PE spectrum (winter)
% PE euk split: 4 (cryptophyte-type PE) if BL2:GL3 is this far below the file's Syn
% (old-class 4: -0.44 to -0.79; Syn-like low-PE euks ~0) ...
cfg.sig.peeuk4_dBL2GL3 = -0.3;
cfg.sig.peeuk4_dGL2GL3 = -0.15;     %... or GL2:GL3 this far below Syn where BL2/GL3 are unusable (old 4: -0.21 to -0.34)
cfg.sig.crypto_dB_sd = 2;           %crypto-type spectrum also at least this many robust SDs of the file's Syn spectrum below Syn (summer Syn spread is wide)
cfg.sig.peeuk_spec_PEchl_below_syn = 0; %PE euks entering on spectrum alone need PE:chl at least this far below the Syn median (unless GL2 saturates)
cfg.sig.crypto_syn_low_prc = 1;      %crypto-type spectrum (unsaturated PE euks): below this percentile of the file's Syn spectrum (every Syn pigment type) ...
cfg.sig.crypto_syn_low_margin = 0.1; %... minus this
cfg.sig.peeuk_spill_sd = 3;         %PE present on large particles: PE:chl this many robust SDs above the large Euks' PE:chl-vs-chl trend (chl spillover), no higher than the valley below a separate upper (PE) mode of the residuals where there is one (PE euks / particles in the Euk set widen the SD) ...
cfg.sig.peeuk_spill_min_n = 50;     %... when there are at least this many large Euks (else fixed pe_min_PEchl / peeuk_min_GL2)
cfg.sig.peeuk_spill_peak_rel = 0.3; %... upper mode peak at least this fraction of the dominant (spillover) peak ...
cfg.sig.peeuk_spill_min_sep = 0.6;  %... at least this far above it (log10 PE:chl; two Euk modes without PE: 0.4-0.6) ...
cfg.sig.peeuk_spill_local = struct('on', true, 'bin', 0.25, 'min_n', 8, 'max_above', 1.2, 'sd', 3); %step 43: bright large Euks' spillover, chl bin by chl bin (lower quartile + sd spill SDs; bins more than max_above over the linear trend skipped; 1:1 with chl past the last bin); raises the linear floor only (AR92 14Aug2025(3) S17)
cfg.sig.peeuk_spill_max_valley = 0.6; %... with the valley density at most this fraction of the lower peak (PE modes 0.36-0.49; Euk modes 0.68-0.87)
% class 6, PE euk cluster: Euk-with-Syn (5) events forming one compact population with
% their own PE. PE:chl and GL2:GL3 robust SDs of the class-5 events (usable spectra) at
% most max_sd_*; among those within win_sd of the centre (at least min_n) GL2 rising
% with BL3 (robust slope within slope, correlation at least min_r) and median GL2:GL3
% at least min_dGL2GL3_syn above the file's Syn: they take class (6). Matched live
% files show these are Euks whose PE channels are raised by preservation (27 Nov 2026):
% tables and scoring count class 6 as Euk
cfg.sig.peeuk_cluster = struct('on', true, 'class', 6, 'min_n', 50, 'max_sd_PEchl', 0.18, 'max_sd_GL2GL3', 0.06, ...
    'win_sd', 3, 'slope', [0.7 1.3], 'min_r', 0.7, 'min_dGL2GL3_syn', 0.15, ...
    'accept_members', true); %step 49a (1 Jan 2027): the SD limits test the cluster members' own spread, not the seed group's (AR43 C02N24: a few class-5 events between the Syn and class-6 spectra widened the seed SD past 0.18 and lost 87 class-6 events)
cfg.sig.peeuk_sat_spectrum = true; %true: saturated events with a usable BL2:GL3 go by spectrum: GL2-saturated ones are crypto only with a crypto-type spectrum, and BL3-saturated ones (PE:chl overstated) with a Syn/spillover-like spectrum are not PE euks
cfg.sig.sat_frac = 0.98;            %raw value >= this fraction of the file's channel maximum counts as saturated
cfg.sig.chl_fill = struct('on', true, 'max_GL2GL4', -2, 'min_n', 50, 'min_r', 0.7, 'pe_on', true, 'pe_window', 2.5, 'soft_frac', 0.9, 'top_window', 1, 'top_gap', 0.1, 'top_min_n', 100, 'top_slope', [0.7 1.05]); %merged chl (assign_class_v2, 18 Dec 2026): where BL3 saturates, chl from GL4 (680/40) by a robust RMA line through the file's unsaturated no-PE events (at least min_n, correlation at least min_r); no-PE branch only: GL2 - GL4 below max_GL2GL4 (Euks -4 to -2, PE cells above) and GL2 unsaturated; PE cells after classification (pe_on, 19 Dec 2026): class 4 BL3 on GL4+BL2, class 5 and BL2-saturated cryptos the no-PE line shifted by the class offset, fits through each class's unsaturated events within pe_window of the BL3 ceiling (chl only, never a class); soft_frac: BL3-H compresses from about 0.9 of its maximum (AR95: pile-up from 0.89, departure from GL4), so events there count as clipped for both fills; top_*: the no-PE line is fitted (OLS, BL3 on GL4) through events whose whole-range prediction is top_window to top_gap log below the clipping level, if at least top_min_n and its slope within top_slope times the whole-range slope; else the whole-range slope through that window's median
cfg.sig.min_ref_n = 50;            %assign_class_v2: events needed for a file reference (Syn spectrum and size, Euk chl-size line, pulse width, GMM fit, class-5 PE floor); fewer: defaults or the step is skipped
% crypto split into dim (3) and bright (4), assign_class_v2: red-shifted BL2:GL3 (below
% crypto_red_dB_ref against the window Syn, crypto_syn_ref_window; else crypto_red_dB
% against all Syn) is dim; then, among the unsaturated main-spectrum events, the lower
% group of a per-file 2-group fit in PE (Syn equivalents) is dim, accepted only if ...
cfg.sig.crypto_split_min_n = 40;    %... there are this many crypto-type events with a usable spectrum,
cfg.sig.crypto_min_group_n = 15;    %... each group has this many,
cfg.sig.crypto_max_sd_PE = 0.4;     %... both are compact in PE (robust SD, log10) ...
cfg.sig.crypto_syn_ref_window = [-0.40 -0.10]; %red/main crypto split against Syn in this BL2-GL2 window (type B since the D type was added; [] = all Syn), cut crypto_red_dB_ref ...
cfg.sig.crypto_syn_ref_min_n = 50;   %... if the file has at least this many of them (else all Syn and crypto_red_dB)
cfg.sig.crypto_red_dB_ref = -0.70;   %... valley between red (-0.88) and main (-0.48) groups in 20 cruises
cfg.sig.crypto_pe_fit_sat = true;  %the PE split is fitted with GL2-saturated main-spectrum cryptos at their BL2-estimated PE (unsaturated alone pile up below saturation: AR61B preserved C18N05); they still stay bright
cfg.sig.crypto_pe_follow = true;   %no PE split: main-spectrum events within crypto_pe_follow_dB above the red cut are low-PE (3) when nearer the red group in PE and the red and high-PE groups are crypto_min_sep apart (AR99 preserved C14N18) ...
cfg.sig.crypto_pe_follow_dB = 0.15; %... (BL2:GL3, log10)
cfg.sig.crypto_both_spectra = true; %PE euks with BL2:GL3 below the median-relative crypto cut and GL2:GL3 below every Syn type are crypto-type whatever their PE (AR92 preserved C25N02)
cfg.sig.crypto_loose_max_dG = 0.1; %high-PE crypto route (PE > crypto_min_PE_above_syn, BL2:GL3 < median-relative cut): GL2:GL3 must also be below this, log10 relative to the file's Syn median, where GL3 is usable and GL2 unsaturated; Inf = off (AR92 preserved C21N19). 0 changed 113 live events (mostly real cryptos just above the Syn median), 0.1 changes 3
cfg.sig.crypto_join_group = true;  %PE euks on the file's main crypto spectrum (within crypto_join_sd robust SDs of the median BL2:GL3 of crypto-type events at or above dB_low, at least crypto_min_group_n of them) are crypto-type whatever their PE (AR70B 17Nov2022(3) Sample(45)) ...
cfg.sig.crypto_join_sd = 3;        %...
cfg.sig.crypto_join_max_sd = 0.06; %... robust SD capped at this (log10) ...
cfg.sig.crypto_join_min_PE = 0.5;  %... and PE above this (log10 Syn, ~3 Syn; Euk with Syn hold about one)
cfg.sig.crypto_join_cut = struct('on', true, 'below', 0.15, 'above', 0.1, 'max_sd', 0.06, 'sd', 3, 'min_PE', 0.5, 'min_dG', 0.15);  %a tight crypto cluster straddling dB_cut is taken whole (assign_class_v2; live EN608 04Feb2018G Sample(29)-(34)): seeds are usable events with PE above min_PE (log10 Syn) and BL2:GL3 from dB_cut-below to dB_cut+above; at least crypto_min_group_n seeds, robust SD <= max_sd in both BL2:GL3 and GL2:GL3, centre GL2:GL3 more than min_dG below Syn's; events within sd robust SDs in both join. Preserved runs get it too
cfg.sig.crypto_pe_gap_max = 0.5;   %(real splits 0.09-0.37: EN668 C001N01, MV428N03, AR92 C25N02, EN706 11Aug2023(8) Euk(3); one unbroken line 0.66-0.91: AR77 13Oct2023(4) Sample(2), EN727 25Jan2025(4) Sample(9), AR61B C18N05) 'gmm2d' PE split: accepted only if the density between the centres falls to this fraction of the lower peak (pe_gap_ratio; Inf = no test) ...
cfg.sig.crypto_pe_gap_bw = 0.1;    %... kernel bandwidth (log10 PE)
cfg.sig.crypto_split_small = struct('on', true, 'min_n', 8, 'min_sep', 5, 'max_gap', 0.2); %a group below crypto_min_group_n still splits when it has min_n events, separation >= min_sep and gap ratio <= max_gap (AR77 13Oct2023(8) Sample(1): 10 / 194, sep 7.7, gap 0.06)
cfg.sig.crypto_split_sat_margin = 0.1; %with GL2-saturated events in the fit, no split when the low centre is within this (log10 Syn PE) of the saturation PE: the pile-up under the GL2 ceiling, not a group (AR61B 11Nov2021(7) Sample(39): low centre 0.90, ceiling 0.95); Inf = off
cfg.sig.crypto_min_PE_syn_prc = 1;  %crypto PE floor: unsaturated crypto-type events with PE below this percentile of the file's Syn PE are not crypto (they go on to Euk or unassigned); 0 = off
cfg.sig.crypto_floor_gap_max = 0.5; %... applied only where the PE density between the below-floor events and the rest of the crypto group dips to this fraction of the lower peak (pe_gap_ratio); a continuous cloud keeps its dim tail (preserved EN627 C03N03, AR99 C02N16); Inf = floor everywhere
cfg.sig.crypto_red_dB = -0.77;    %BL2:GL3 cut relative to the file's Syn (without crypto_syn_ref_min_n window Syn) (red group -0.85 to -1.0, main group -0.55 to -0.67)
cfg.sig.crypto_red_valley = struct('on', true, 'window', [-0.80 -0.50], 'bw', 0.03, 'min_n', 10, 'max_gap', 0.3, ... %per-file red/main crypto cut (step 26; crypto_red_split): the cut moves to a dip in the crypto BL2:GL3 density inside window (deepest local minimum over the lower side peak at most max_gap, min_n events each side; EN617 C05N06 pro: -0.59) ...
    'nodip', 0.6, 'max_sd', 0.1, 'near', 0.1, 'nodip_valid', false); %... and a spectrum with no dip deeper than nodip, robust SD <= max_sd and median within near of the cut goes whole by its median (EN617 C02N01: -0.706, all red). 346 preserved hold-out runs: 20 changed, +65 events agreeing with the hand gates
cfg.sig.crypto_red_valley.far_guard = true; %step 31: skip the whole-group call when a separate group (>= min_n) lies below the window beyond a dip <= max_gap (EN720 C07N06 preserved; live hold-out: no file changes, on for consistency)
cfg.sig.sybr_comp = struct('on', false, 'c', 5.6, 'min_frac', 0.1, 'flag_min', 0.25, 'crypto_gate', 0.25, 'crypto_gate_min_n', 10); %crypto_gate: step 44, corrected BL2 in the crypto-type tests in runs whose cryptos' median correction is >= this (Inf: off; needs on, preserved only) %step 31, SYBR carryover: crypto split and BL2-based PE use BL2 - c*BL1-H (c from hbac-run bacteria, 5.3-5.9 in 6 cruises); live runs are not stained (on in discrete_config)
cfg.sig.crypto_2d = struct('on', true, 'max_gap', 0.5, 'boundary_r', 0.5, 'current_guard', false, 'boundary_mahal', true); %2D crypto split in [BL2:BL3, PE] (step 30): where no PE split is accepted, a two-group fit gives two centres and the cryptos are cut by a straight line at the density minimum between them if it dips to max_gap (each side >= crypto_min_group_n, low side not at the GL2 ceiling, not where the current classes already show a 2D gap); then each crypto goes to the nearer class-3/4 median when closer by the factor boundary_r (0 = off). 345 preserved hold-out runs: +263 events agreeing with the hand gates; 360 live hold-out files +535 against the old classes. current_guard: also not where the current classes already show a 2D gap (off: blocked EN617 C05N06)
cfg.sig.crypto_abs = struct('on_split', true, 'on_spec', true, 'split_590_only', true, 'split', -0.60, 'split_590', -0.40, ... %step 32: fixed crypto cuts on the bead-calibrated BL2:GL3 scale
    'valley_hw', 0.1, 'spec', -0.25, 'spec_590', -0.12, 'min_below_syn', 0.1, 'skip_pe_steps', true, 'bl2_590_until', datenum(2018, 7, 1), 'nosyn', true, 'self_ref', true, 'self_gap', 0.12, 'self_reach', 0.08, 'self_pe', true, 'nosyn_spec', true); %split: low/high-PE cut (split_590 while BL2 was 590/40, before bl2_590_until; split_590_only: only then), moved to a dip within valley_hw; spec: crypto-type spectral floor (the Syn-relative cut is raised to it, never above -min_below_syn); skip_pe_steps: no crypto_2d / PE-follow / boundary pass where the fixed split is used. EN608 low-PE dropouts and high-PE cryptos in Syn clump (CLASSIFIER_RULES.md step 32). Step 33: nosyn - the fixed split_590 cut also in files with no Syn reference; self_ref - the cut moves to self_gap below the main crypto peak when that peak sits right of cut - self_reach (AR29 28-29 Apr); self_pe - only if the peak's events are high-PE (median PE >= crypto_min_PE_above_syn); nosyn_spec - the no-Syn-reference cut only for events with a crypto-type spectrum (BL2:GL3 < spec_590), others keep the PE-floor call (AR28B 10 Apr)
cfg.sig.crypto_abs.post_default = true; cfg.sig.crypto_abs.post_min_n = 20; cfg.sig.crypto_abs.post_dense_max = 0.2; %step 40: the fixed split (split, -0.60) after the 590/40 period too, with at least post_min_n unsaturated cryptos, unless the crypto spectrum's density within valley_hw of the cut exceeds post_dense_max of its peak (a group straddling the cut: PE steps as before)
cfg.sig.crypto_size_outlier = struct('on', true, 'k', 3, 'min_n', 20, 'min_sd', 0.1); %step 39: crypto-type events more than k robust SDs (at least min_sd) below the file's median size of unsaturated crypto-type events (at least min_n of them) are unassigned
cfg.sig.crypto_valley_keep = struct('on', true, 'max_gap', 0.3, 'boundary', true); %where the red cut sits in a clear BL2:GL3 dip (crypto_red_split gap <= max_gap) the spectral split decides low-PE vs high-PE: PE-follow, the 2D fallback split and (boundary) the 2D boundary pass are skipped (assign_class_v2; live HRS2303 03May2023(2) Sample(43), user call 15 Dec 2026). Preserved runs get it too
cfg.sig.crypto_join_pechl = struct('on', false, 'k', 3, 'above', 0.15, 'min_n', 15, 'min_sd', 0.05); %step 41 (preserved only, discrete_config): PE euks within 'above' of the crypto spectrum cut whose size and PE:chl lie within k robust SDs of the file's crypto group join it, and stay out of the spectral split (EN649 C02N03, EN655 C11N11, EN661 C13N01 class 5)
cfg.sig.crypto_min_chl_above_syn = Inf; %step 41 (preserved only): cryptos need chl (BL3) at least this far above the Syn median; else unassigned (Inf: off)
cfg.sig.crypto_syn_clump = struct('on', false, 'PEchl_within', 0.2, 'max_chl_above', 0.8); %step 41 (preserved only): unsaturated cryptos with PE:chl above Syn's median - PEchl_within and chl below Syn + max_chl_above are Syn clumps (class 11; EN644 C29N02)
cfg.sig.crypto_euk5_spec = struct('on', false, 'margin', 0.35, 'min_n', 10, 'fallback', false, 'fallback_below_syn', 0.35); %step 42: class 5 with crypto BL2:GL3 -> crypto (preserved)
cfg.sig.crypto_min_sep = 3;        %PE split (and crypto_pe_follow): group centres this many pooled robust SDs apart
cfg.sig.crypto_min_PE_above_syn = 1; %without an accepted per-file split, crypto-type events with PE < this above Syn (log10, ~10 Syn) are dim (3), brighter are bright (4); EN727 dim groups ~0.25-0.75, bright 1.2-2.2
cfg.sig.crypto_gl3_clip = true; %step 34 (Dec 2026): GL3-clipped events with PE > crypto_min_PE_above_syn above Syn are crypto-type, like GL2-saturated ones (BL2 590/40 cruises clip GL3 first: EN608, AR28B, AR29 high-PE crypto about doubles)
cfg.sig.crypto_min_PE_rel_syn = -0.7; %step 34 (Dec 2026), BL2 590/40 runs only: events made crypto-type only by the fixed step 32 cut or the no-Syn-reference GL2:GL3 test need PE no more than this (log10) below Syn, else unassigned; NaN = off
cfg.sig.crypto_spec_pe = true; cfg.sig.crypto_spec_pe_dPEchl = 0.5; cfg.sig.crypto_spec_pe_syn_prc = 5; %step 36 (Dec 2026): a clear crypto-type spectrum counts as PE (PE-euk test and has_pe in the class rules) when PE:chl is at least dPEchl above the clear large Euks' median and BL2:GL3 is also below the Syn syn_prc percentile by the crypto cut (EN608 01Feb2018(2) C030N05/N01 PE runs: cryptos below the spillover floor)
cfg.sig.crypto_euk_dB = Inf; %step 37 (Dec 2026): crypto-type events must sit at least this far below the clear large Euks' BL2:GL3, else unassigned; off for live runs (live cryptos sit only ~0.65 below the Euks); preserved 0.3 (discrete_config)
cfg.sig.euk_local_ref = struct('on', true, 'bw', 0.25, 'min_n', 20, 'cut', 0.6, 'fill_ahead', true); %step 45 (1 Jan 2027): the class-5 chl tests (Syn-reject route, low-chl test, class_rules Euk line) use a local Euk chl-size median (bins bw wide, at least min_n Euks; slope of the last three bins past the end; straight line where no bin qualifies) with a fixed cut log below it (user pick 0.6); the straight line ran 0.2-0.4 low for large Euks (AR92 18 Aug). fill_ahead (step 47): BL3-saturated candidates get the class-5 chl fill before the tests, or are exempt where it cannot be fitted
cfg.sig.euksyn_max_chl_below_euk = 0.5; %Euk-with-Syn (5) more than this below the Euk chl-size line (log10, ~3x) are Syn on a particle (8)
cfg.sig.euksyn_low_chl_class = 0;   %class for Euk-with-Syn events below that: 0 = leave unassigned (they match neither Euk with Syn nor Syn on particle; the main Syn-on-particle rule can still take those that fit it), 8 = Syn on particle
cfg.sig.euksyn_min_syn_PE_prc = 1;   %Euk with Syn (5) needs GL2 at least this percentile of the file's Syn GL2 (one Syn's PE); below -> Euk (1). 0 = off
cfg.sig.euksyn_need_pe = false;        %Euk with Syn (5) needs has_pe (else Euk): preserved only (discrete_config); live has_pe is a fixed PE:chl cut that bright Euks with one Syn's PE fail
cfg.sig.euksyn_max_PE_above_syn = 0.6; %Euk with Syn (5) with PE (GL2, BL2-estimated where GL2 saturates) more than this above the main Syn cluster's GL2 mode (log10, ~4 Syn) ...
cfg.sig.euksyn_pe_shift = false;      %Euk with Syn (5) with GL2:GL3 above the file's Syn 99th percentile (and euksyn_pe_shift_min_dG above the median) -> class 6 (PE raised by preservation): preserved only (discrete_config); live class 5 sits inside the Syn spectral range
cfg.sig.euksyn_pe_shift_min_dG = 0.15; %... at least this above the Syn median GL2:GL3 (log10)
cfg.sig.euksyn_clump_PEchl_tol = 0.3;  %... and PE:chl from that PE within this of the Syn's, meeting the class-11 rules: Syn clump (MVCO MV418N01: saturated class 5 at ~12 Syn)
cfg.sig.euksyn_min_core_sd = 3;      %... and at least the main Syn GL2 mode minus this many robust SDs of the Syn near it (a dim Syn group pulls the percentile down); 0 = percentile only
cfg.sig.euksyn_min_PEchl_above_euk = 1; %Syn-check rejects re-checked as Euks carry Syn PE if PE:chl is this far above the file's Euks (log10)
cfg.sig.syn_PEchl_tol = 0.7;       %Syn events within this of the file's Syn PE:chl ...
cfg.sig.syn_size_tol = 1;          %... and no more than this larger than its Syn ...
cfg.sig.syn_size_tol_below = 0.5;  %... or this smaller (Syn size spread is ~0.2) ...
cfg.sig.syn_size_sd = 4;           %... widened to this many robust SDs of the file's Syn size,
cfg.sig.syn_size_max_below = 0.8;   %... but never more than this below the Syn median (tiny PE signals ~1.5 below are not Syn)
cfg.sig.syn_PE_tol_below = 0.5;     %Syn GL2 no lower than the Syn median minus the larger of this ...
cfg.sig.syn_PE_sd = 4;             %... and this many low-side SDs of Syn GL2
cfg.sig.syn_PE_gap_bw = 0.08;        %Syn PE floor raised to a PE gap (found before the Syn check): KDE bandwidth (log10)
cfg.sig.syn_PE_gap_frac = 0.1;       %... gap = local minimum below the Syn peak with density under this fraction of the peak
cfg.sig.syn_PE_gap_rise = 2;         %... and density rising again below it by at least this factor (a separate faint-PE pile)
cfg.sig.syn_PE_gap_min_pile = 10;    %... with at least this many events below the gap
cfg.sig.syn_PE_gap_min_n = 200;      %... only when there are at least this many Syn
cfg.sig.syn_PE_gap_peak_above_edge = 0.2; %... Syn peak taken at least this far above the GL2 trigger edge (Inf = old: highest density anywhere; AR92 14Aug2025(3) S18 trigger pile outnumbered Syn before the Syn check)
cfg.sig.syn_PE_gap_peak_ref = 0.3; %... and from the reference Syn's PE peak (highest local max within this of its median GL2) when the density peak lies more than this below it (AR29 C68N8 trigger pile; Inf = off; 28 Dec 2026)
cfg.sig.syn_PEchl_sd = 5;          %... and Syn may have up to this many robust SDs more PE per chl than the file's Syn (dim-chl Syn); detritus cut for Syn uses pro_chlSSC_sd SDs
cfg.sig.syn_GL2GL3_tol = 0.25;     %... within this of the file's Syn PE spectra (bright Syn spread ~0.04; 0.15 until classifier review step 3, which left ~7,100 reference Syn just outside it in the held-out runs) ...
cfg.sig.ratio_min_above_floor = 2; %... checked only where GL3 is 100x above its floor (dim summer Syn at 10-30x are too noisy)
cfg.sig.syn_comp_min_weight = 0.01;%... measured from the range of the file's Syn components (pigment types mix), ignoring components under this weight
cfg.sig.comp_ratio_min_above_floor = 1; %... for that range, component mean GL3 need only be 10x above its floor (means are much less noisy than events)
% particle-associated Syn: one or a few Syn on, or inside, a larger particle
% (aggregate, detritus, or a grazer such as a nanoflagellate that has eaten Syn);
% Syn spectrum and about one Syn's pigment, scatter well above the file's Syn
cfg.sig.synpart_PEchl_tol = 0.3;   %PE:chl and ...
cfg.sig.synpart_GL2GL3_tol = 0.15; %... PE spectrum match the file's Syn
cfg.sig.synpart_BL3_below = 0.5;   %chl within 3x below (partly digested) ...
cfg.sig.synpart_BL3_above = 0.6;   %... to 4x above (several Syn) the file's Syn
cfg.sig.synpart_min_size_above = 0.4; %scatter more than ~2.5x the file's Syn ...
cfg.sig.synpart_size_sd = 3.5;     %... and beyond the file's Syn size spread (robust SDs), so the
cfg.sig.syn_trend_fallback_slope = 0.65; %... with fewer than min_ref_n core Syn, the trend is the line through the Syn centre at this slope (median fitted slope 0.64 over 407 preserved hold-out runs; the old fallback was flat ~1.2 log above the Syn chl)
cfg.sig.synpart_below_trend = 0.3;  %... and chl this far below the core Syn chl-vs-size trend extended to its size (large Syn follow the trend)
                                   %    large end of a broad summer Syn cluster stays Syn; no upper limit
cfg.sig.synpart_wide = struct('on', true, 'PEchl_tol', 0.5, 'BL3_above', 1.0, 'below_trend', 0.15); %wider Syn on particle for events still unassigned after the catch-all
cfg.sig.synpart_lowpe = struct('on', true, 'pe_win', 0.3, 'max_per_1000', 2.5); %chl-edge test on Syn on particle only where large Syn-PE:chl events within pe_win of the PE trigger reach max_per_1000 per 1000 Syn (v2 2027-01-02b)
    %(chl:SSC below detritus_max_chlSSC): PE:chl within PEchl_tol of Syn, chl up to Syn + BL3_above, below_trend under the Syn chl-vs-size trend
    %(step 22, Dec 2026; live hold-out +3,633 class 8 in 336 of 360 files, 99% unassigned in the old classes; preserved CHL +11,104 in 172 of 176, 99.4% outside every hand gate)
cfg.sig.euk_chlSSC_tol = 0.7;      %Euk events no more than this below the file's Euk chl:size
cfg.sig.euk_min_size_below_syn = 0.5; %Euks no smaller than ~3x less scatter than the file's Syn
cfg.sig.euk_rescue_size_above_syn = 0.5; %events in detritus-named components return to Euk if in the Euk chl:size band, no PE, and this much larger than Syn
cfg.sig.nonphyto_min_n = 50;       %Euk chl:size cut uses the midpoint to the non-phyto particles when there are this many of them
cfg.sig.edge_pro_band = 0.4;        %non-Pro-setting files: band above the chl trigger edge where no-PE events pile up (~0.4 thick in AR95 19Oct Euk(20)); defines the trigger-noise pile, and Syn rescue seeds lie above it
% (the Pro-tail cut, edge_pro_size_above_syn, was removed Nov 2026: it sliced real small-Euk clusters in summer files; see assign_class_v2 'Euks carry no PE')
cfg.sig.edge_pile_max_frac = 0.5;   %non-Pro files: where no-PE events in that band are more than this fraction of chl events (pre-2019 trigger-noise pile) ...
cfg.sig.edge_pile_fit_ratio = 1;    %... they enter the mixture fit sample at most this many times the other events
cfg.sig.euk_gap_size_above = 1;     %chl gap at the bottom of the Euks: small no-PE particles (smaller than Syn + this) ...
cfg.sig.euk_gap_bw = 0.05;          %... KDE bandwidth of their chl (log10)
cfg.sig.euk_gap_min_above_edge = 0.2; %... Euk peak at least this far above the chl trigger edge
cfg.sig.euk_gap_frac = 0.3;         %... gap = local minimum below the peak with density under this fraction of the peak (0.1 until v2 2026-12-29a: EN608 dips at 0.2 of the peak failed the shallow size test by a hair and flickered) ...
cfg.sig.euk_gap_alt_peak_frac = 0.5; %... no gap below the Euk peak: retry from higher local maxima with at least this fraction of its density (EN608 peak in the low-chl tail, Dec 2026) ...
cfg.sig.euk_gap_frac_shallow = 0.45; %... or under this fraction if the Euks below the gap are smaller than those above it (noise-pile edge, EN727 Jan 2025; 0.3 until step 19: EN727 25Jan2025(5) Sample(27) trough at 0.40 of the peak) ...
cfg.sig.euk_gap_shallow_size_below = 0.5; %... by this much in median size (log10; EN727 0.61-0.72; small Euks on the chl-size line TN368 preserved C81N18 0.33, HRS2303 04May2023(6) 0.39) ...
cfg.sig.euk_gap_shallow_window = 0.5; %... comparing with Euks up to this far above the gap
cfg.sig.euk_gap_rise = 1.5;        %... and density rising again below it (pile at the trigger) by at least this factor ...
cfg.sig.euk_gap_min_pile = 20;      %... with at least this many events below the gap
cfg.sig.euk_gap_cell_max_fedge = 0.12; %... and not above a cell cloud: under this share of the events below the gap within 0.15 of the chl edge, the dip is skipped (v2 2026-12-29c; EN617 preserved small-Euk clouds 0.05-0.09, all hold-out gaps preserved and live >= 0.156)
cfg.sig.euk_gap_min_n = 200;        %... only with at least this many candidate particles
cfg.sig.euk_chl_in_v2 = true;       %per-file Euk chl:size cut (euk_chl_cut) inside assign_class_v2 (live files). discrete_config keeps it off: preserved runs get the same cut in assign_class_discrete after their Pro steps
cfg.sig.euk_chl.on = false;         %... (live and preserved; discrete_config changes only pile_gate) ...
cfg.sig.euk_chl.core_above_edge = 0.8; %... from the file's clear Euks, this far above the BL3 trigger edge ...
cfg.sig.euk_chl.core_min_n = 30;    %... at least this many ...
cfg.sig.euk_chl.below_core = 0.6;   %... Euks need chl:size above their median less this ...
cfg.sig.euk_chl.cut_max = 1.2;      %... with the cut no higher than this ...
cfg.sig.euk_chl.max_GL2GL3 = 0;     %... removing only Euks also below this GL2:GL3
cfg.sig.euk_chl.ridge_slope = 0.5;  %also unassign Euks below the line BL3 = a + slope*size through the clear Euks ...
cfg.sig.euk_chl.ridge_k = 3.5;      %... by this many of their robust SDs ...
cfg.sig.euk_chl.ridge_min_sd = 0.1; %... the SD at least this
cfg.sig.euk_chl.pe_edge_win = 1.0;  %also unassign Euks within this of the BL3 trigger edge ...
cfg.sig.euk_chl.pe_above_core = 0.8;%... with PE:chl this far above the clear Euks' median
cfg.sig.euk_chl.pile_gate = true;   %... only where the low chl:size no-PE particles pile up at the chl trigger (live only; discrete_config turns it off) ...
cfg.sig.euk_chl.pile_win = 0.3;     %... their chl density peaking within this of the BL3 edge ...
cfg.sig.euk_chl.pile_min_n = 30;    %... with at least this many of them ...
cfg.sig.euk_chl.pile_bw = 0.08;     %... (KDE bandwidth, log10) ...
cfg.sig.euk_chl.pile_valley_rise = 1.5; %... and only below the first valley above the pile (density rising again by this factor above it)
cfg.sig.euk_gap_peak_local = true;  %... Euk peak = highest local maximum above the edge window when the window's top density is only the trigger pile's slope (Nov 2026, AR39B)
cfg.sig.euk_gap_pile_max_above_edge = 0.7; %... and only where the population below the gap peaks within this of the chl edge (trigger noise; underway piles 0.37-0.60, a real small-Euk cluster in MVCO ~1.0)
cfg.sig.euk_gap_mid_cluster = true;  %... (runs without Pro settings) and no separate density peak (local maximum euk_gap_rise x above the gap) between that window and the gap: the gap is then above a small-Euk cluster, not the pile (live EN617 21Jul2018B Sample(45)-(83): small Euks at chl ~0 cut at 0.65 in 23 of 39 files, Dec 2026). Not in Pro-setting runs: there the peak below the gap is the Pro/background cloud (AE2426 Pro runs)
cfg.sig.euk_gap_mid_w = 0.05;     %... the mid-cluster test counts events (gap candidates plus Pro) within +-this of each chl level ...
cfg.sig.euk_gap_mid_z = 3;        %... and the local maximum must exceed the counts at the gap and in the dip between it and the pile by euk_gap_rise x and by more than this many counting SDs (EN608: noise-tail wiggles of 13-30 events vetoed the gap in 44% of files; EN617 21Jul2018B cluster z ~10; Dec 2026)
cfg.sig.pro_in_euk_runs = true;        %runs without Pro settings: unassigned no-PE events at the chl edge that are cells (not the trigger pile) become Pro, a lower bound (assign_class_v2) ...
cfg.sig.pro_eukrun_size_above = 0.25;  %... no larger than Syn + this ...
cfg.sig.pro_eukrun_size_below = 1.1;   %... no smaller than Syn - this ...
cfg.sig.pro_eukrun_max_chlSSC = 1.4;   %... chl:size below this ...
cfg.sig.pro_eukrun_min_n = 50;         %... at least this many
cfg.sig.pro_eukrun_max_sd_chl = 0.15;  %... and a chl spread (robust SD of BL3) no larger than this: trigger-cut Pro 0.03-0.14, scattered background 0.15-0.26 (Inf: off)
cfg.sig.pile_AH_below_ref = 0.15;      %trigger-noise pile: median chl pulse log10(A/H) more than this below the pulse reference (pile 0.24-0.33 below; cells within 0.1) ...
cfg.sig.pile_AH_below_ref_event = 0.25;%... single events this far below stay unassigned when the rest are cells
cfg.sig.pile_max_sd_chl = 0.06;        %... without pulse width: chl robust SD below this (pile 0.02-0.03, cells 0.07-0.4) ...
cfg.sig.pile_min_frac_edge = 0.7;      %... more than this fraction within 0.1 of the chl edge ...
cfg.sig.pile_max_rho = 0.2;            %... and no size-chl relation (|Spearman rho| below this; cells 0.2-0.9)
cfg.sig.dim_euk_class = false;         %class 10, small Euk-like cells with low chl for their size (AR77 branch): no PE ...
cfg.sig.dim_euk_size_above = [0.25 1.0]; %... size from Syn + (1) to Syn + (2) ...
cfg.sig.dim_euk_max_chlSSC = 0.8;      %... chl:size below this (AR77 branch ~0.6; summer small Euks peak at 1.0-1.4) ...
cfg.sig.dim_euk_min_n = 200;           %... at least this many, and cells (not the trigger pile)
cfg.sig.nope.on = true;                %no-PE phyto by density rules (Dec 2026 prototype; assign_class_v2 'no-PE phyto by density rules'): Pro and class 10 from density basins in size vs chl, not mixture components
cfg.sig.nope.bw = 0.06;                %... basin map: Gaussian smoothing SD (log10) ...
cfg.sig.nope.grid = 0.02;              %... histogram cell (log10) ...
cfg.sig.nope.merge = 0.6;              %... basins merged where their saddle is at least this x the lower peak ...
cfg.sig.nope.floor = 0.05;             %... a basin's events below this x its peak density are not in it ...
cfg.sig.nope.pro_min_n = 50;           %... a Pro basin has at least this many events ...
cfg.sig.nope.pro_max_size_rel_syn = 0;  %... and its peak no larger than Syn size plus this (fall Pro clusters at Syn size: AE2426 08Nov pro(7) Pro(15); small Euks at Syn size are brighter than Syn in chl:size, which the chl:size rule excludes) ...
cfg.sig.nope.pro_max_sd_chl = 0.3;     %... and compact as a whole cluster: chl and size robust SD no more than these (Pro basins 0.15-0.21 in HRS2609, AR82A; EN644 preserved C09N18 trigger cloud 0.31, 0.39) ...
cfg.sig.nope.pro_max_sd_size = 0.285; %... (Dec 2026: real Pro basins up to 0.283; 0.285 cut EN644 preserved C01N07 false Pro 671 -> 433, no change in the 7 runs with wide real Pro)
cfg.sig.nope.pro_min_peak = 0.5;       %... and dense enough to be a population: peak of the smoothed histogram (events per grid cell) at least this (Dec 2026, 374 scored runs: real Pro basins min 0.59, 5th pct 1.2; false median 0.25, 30 of 42 below 0.5, e.g. EN661 preserved C01N07 0.24, a 122-event patch on the chl trigger in a winter detritus sample)
cfg.sig.nope.pile_band = 0.1;          %... a basin with over pile_frac of its events within pile_band of the chl trigger edge is tested as a pile on those events alone
cfg.sig.nope.pile_frac = 0.3;          %(HRS2609 19Aug2026(2) Pro(8) band: 0.43 of its basin; trigger-cut Pro basins 0-0.11)
cfg.sig.nope.lp_route = false;         %large Pro by the Pro-vs-Euk spectral boundary (lp_lda; preserved only, discrete_config)
cfg.sig.nope.lp_min_score = 0.3;       %... basin mean score at least this (HB1907 C04N02 CHL deep Pro basin 0.46: the basin holds both halves the mixture split, one on the Euk side)
cfg.sig.nope.lp_min_peak = NaN;      %... sparse large Pro: in Pro-setting runs a basin with peak below pro_min_peak but at least this may take the large-Pro route (NaN: off; preserved sets it)
cfg.sig.nope.lp_min_above_edge = 0.5; %... if its peak is at least this above the BL3 trigger
% Dec 2026 redesign (no-PE phyto by density rules, split-mode fit; test-bed variant t,
% 12 Dec 2026): density-basin Pro in every run type, judged with each basin's own
% tilted (Mahalanobis) spread
cfg.sig.nope.all_runs = true;          %density-basin Pro in every run, not only Pro runs ...
cfg.sig.nope.pro_min_peak_chl_runs = 1; %... with a denser peak needed in runs without Pro settings
cfg.sig.nope.pro_basin_only_chl_runs = true; %... (live) in runs without Pro settings, Pro only from basins that stand apart: no sub-basin, claim, tail, below-pool, large-tail or Euk-run Pro (user call 13 Dec 2026); not in discrete_config
cfg.sig.nope.pro_max_saddle_chl_runs = 0.3;  %... and the basin's highest saddle with another basin at most this x its peak: AR104 21Oct2026(3) Sample(31) 0.58 at the chl trigger, held-out Pro basins 0.00-0.06
cfg.sig.nope.pro_min_above_pile_cut = 0.1; %... and, where the trigger pile is left out of the pool, the basin peak at least this above the pile cut (edge + edge_pro_band): the noise tail cut there makes a false peak (EN617 Jul 2018 0.02-0.04, AR31A 23Oct2018A S2 0.09; user: not Pro, 2 Jan 2027)
cfg.sig.nope.pro_sd_dominant_frac = 0.75;   %a basin holding this share of the no-PE events ...
cfg.sig.nope.pro_sd_dominant_min_n = 1000;  %... and at least this many ...
cfg.sig.nope.pro_max_sd_size_dominant = 0.31; %... may be this wide in size (AR39B HV C14N07)
cfg.sig.nope.pro_mahal = true;         %basin distances from a robust 2x2 covariance (Mahalanobis), not per-axis SDs ...
cfg.sig.nope.mahal_trunc_sd = 2;       %... chl spread from events this far above the trigger where it cuts the cluster
cfg.sig.nope.tail_pro_sd = 3.5;        %Pro basin tail: no-PE events within this distance of a Pro peak are Pro ...
cfg.sig.nope.tail_max_sd = 4;          %... the basin's core no farther than this
cfg.sig.nope.below_pool_pro_sd = 3.5;  %below-pool rescue: low chl:size events within this of a Pro peak are Pro (trigger-cut Pro; HB1907 C19N08, live AR92 Pro(24))
cfg.sig.nope.large_tail_max_dchlSSC = 0.3; %Pro's large tail: larger no-PE events at the Pro peak's chl:size within this ...
cfg.sig.nope.large_tail_max_above_syn = 0.4; %... up to Syn size plus this (live AR79 08Nov2023(9) Sample(35); AR78 per user 11 Dec 2026)
cfg.sig.nope.sub_min_above_edge = 0.2; %Pro sub-basins inside pile and noise basins: peak at least this above the chl trigger (EN720 C06N18)
cfg.sig.nope.pro_trigger_band = 0.2;   %dominant Pro basin failing chl spread is re-measured without events this close to the BL3 trigger; band Pro unassigned (as preserved; v2 2026-12-20b)
cfg.sig.nope.pro_strip_ratio = 1.5;   %trigger pile under a Pro peak: band density over a Gaussian Pro tail above this -> band Pro unassigned ...
cfg.sig.nope.pro_strip_sd = 0.3;      %... Gaussian chl SD of that tail (live AR95 19-21 Oct pile ~150 events, fires in 55 of 197 sampled Pro files; live hold-out 4 of 300 files change)
cfg.sig.euk_low = struct('on', true, 'min_n', 50, 'min_basin_n', 50, 'below_main', 0.6, 'event_below_main', 0.4, ... %low-chl Euk cloud unassigned (euk_low_cloud; replaces euk_chl) ...
    'max_above_edge', 0.3, 'gl2gl3_test', false, 'max_share', 0.5); %... not a cloud holding over max_share of the no-PE Euks (AR77 dim Euk branch, 66-80%)
cfg.sig.syn_junk = struct('on', true, 'grid', 0.02, 'bw', 0.1, 'merge', 0.6, 'floor', 0.05, ... %faint particles named Syn (syn_junk_basins): Syn density basins in BL3 vs GL2 (test, Dec 2026) ...
    'min_n', 10, 'min_below', 0.5, 'strip', 0.25, 'max_valley', 0.4, 'min_dspec', 0.2, 'main_min_GL2GL3', 0.15); %... (27 Dec 2026: min_dspec is the distance in BL2-GL2 and group GL2:GL3 together, either direction; main basin the brightest with GL2:GL3 above main_min_GL2GL3) a basin of >= min_n, peak min_below under the main Syn in BL3 and GL2, valley <= max_valley x its peak, BL2-GL2 >= min_dspec above the main Syn: unassigned
cfg.sig.class12 = struct('on', true, ... %live: high side-scatter nano-Euks, possible coccolithophores (assign_class_v2 class 12; user calls 17 Dec 2026) ...
    'min_ref', 100, 'ref_prc', 30, 'cell', [0.2 0.1], 'cell_min_n', 10, ... %... dS: size above the 30th-percentile size of the file's no-PE Euks (at least 100) in the same FSC x chl cell (0.2 then 0.1 log10, at least 10 there) ...
    'fsc', [0.8 1.75], 'min_chlsize', -0.3, 'chl_above_floor', 0.5, ... %... candidates: classes 0/1 without PE, FSC in this range (log10 1 um bead), chl:size above min_chlsize, BL3 this far above its floor ...
    'ceil', 2.8, 'dS_cand', 0.7, 'min_size', 0.6, 'min_cand', 8, 'euk_dS', 0.5, ... %... 2-D group (user calls 19 Dec 2026): blob peak of candidates with dS above dS_cand, size above min_size, chl below ceil; Euk mode of class-1 candidates with dS below euk_dS ...
    'min_axis', 0.4, 'strip', 0.3, 'strip_sel', 0.35, 'dS_sel', 0.4, 'max_ratio', 0.6, ... %... events within strip of the Euk-mode -> blob axis must dip to max_ratio of the blob's peak; group: beyond the dip, within strip_sel, dS above dS_sel ...
    'min_group', 15, 'r_peak', 0.2, 'min_peak_n', 15, 'min_median_dS', 0.7, ... %... at least min_group, min_peak_n within r_peak of the blob peak, median dS at least min_median_dS (AR95 20 Oct Euk-tail pass out) ...
    'vol_ref', 0.4, 'min_floor', 6, ... %... min_group and min_peak_n are for runs of vol_ref ml or more; smaller runs scale them down by volume, not below min_floor (AR95 Pro runs 0.15 ml: same cells per ml, groups of ~13; user pick floor 6, 19 Dec 2026) ...
    'sparse_on', true, 'sparse_dS', 1.2, 'sparse_margin', 0.3, 'sparse_min_ref', 10, 'sparse_min_n', 3, ... %no group: sparse tier (tier 2, own table columns): dS above sparse_dS, chl sparse_margin below the Euk chl-size curve (bins with sparse_min_ref), at least sparse_min_n (user pick 3); chl: merged (sig.chl_fill)
    'mode_small_side', true, ... %step 49b (1 Jan 2027; Coccolithophore session pick): the Euk mode only from Euks on the small side of the blob (more than 0.2 smaller and at least min_axis away), so Euks beside the blob cannot pull the mode onto it (AR43 11Mar2020a S99) ...
    'synpe', true, 'synpe_max_syn', 0.4, 'synpe_sparse_curve', true, 'synpe_flag_min', 0.5); %step 45 (1 Jan 2027; user call: class 12 with a Syn-PE flag): class-5 events, and class 5 rejected by the low-chl test, inside the selected group's region (tier 1: same axis, valley, strip and dS; tier 2: sparse dS and the same Euk-curve margin, synpe_sparse_curve) are class 12; only with GL2 at most synpe_max_syn log above the Syn median and no crypto spectrum (step 49c); flagged (trace class12_synpe) from synpe_flag_min Syn equivalents of PE up, below that plain class 12 (chl spillover into GL2)
cfg.sig.class13 = struct('on', true, ... %live: very-low-PE Euk cluster (assign_class_v2 class 13, step 35; user call 26 Dec 2026)
    'cz', -2, 'size_above_syn', 0.5, 'dx', 0.15, 'below_syn', 0.7, 'cs', 1.2, ... %seed: chl > 2 SD below the Euk chl:size line, > 0.5 log larger than Syn, BL2:GL3 no more than 0.15 below Syn, PE > 0.7 log below Syn, chl:SSC within 1.2 log of the Euk median
    'bw2', 0.15, 'dens_frac', 0.4, 'md', 2, 'max_axis', 0.6, ... %ellipse: dense core (density >= 0.4 of peak, kernel 0.15 size / 0.3 chl), md SD wide, longest half-axis <= max_axis
    'bw', 0.08, 'min_sep', 0.4, 'max_ratio', 0.6, 'min_share', 0.15, 'min_n', 20, ... %PE modes in the ellipse: >= 0.4 log apart, valley <= 0.6 of the smaller peak, smaller mode >= 15%, >= 20 events above the valley
    'from', [0 1 3 5]); %classes the cluster may take
cfg.sig.long_pulse = struct('on', true, ... %live: flag 10 on Euks with very long side-scatter pulses, chain-forming diatoms (class_labels; user OK 19 Dec 2026) ...
    'min_excess', 0.45, ...          %... SSC log10(area/height) more than this above the median of the file's reference Euks (11 cruises vs IFCB centric chains: partial r 0.39-0.86) ...
    'min_ref', 50, 'min_chl_H', 100); %... reference: class 1/12, raw chl (GL4 position) height above min_chl_H, not saturated; at least min_ref of them
cfg.sig.large_euk = struct('on', true, ... %live: unassigned large pigmented cells are Euk group (assign_class_v2 large_euk; user calls 16-17 Dec 2026) ...
    'min_n', 50, 'ref_prc', 90, 'min_size', 1.4, ... %... larger than the 90th percentile size of the file's Euks without PE (at least 50) and than 1.4 (~10 um from Aug 2019, ~14 um before) ...
    'chl_below', 0.4, ...            %... chl no more than this (log10) below the median chl of those large Euks (0.7 kept the AR43 low-chl cluster; 0.4 keeps 97% of held-out old-class Euks) ...
    'sat_ok', true, ...              %... BL3 and GL4 both saturated: pass ...
    'pe_above', 1.0, ...             %... class 5 where the PE-euk test found non-crypto PE and PE:chl is this far above the large Euks' (else 1) ...
    'synpe_size_above_syn', 2.5, 'synpe_PEchl_below_syn', 0.2); %... Syn-like PE:chl only far beyond clump size (log10 above the Syn) and this far below the Syn's PE:chl: class 5 (large cells carrying many Syn)
cfg.sig.split = struct('on', true, 'min_PEchl', -1.0, 'syn_claim_p', 0.99, 'claim_excl_pro_sd', 4, 'claim_pro_spec', 'PEchl', ... %split mode: mixture fit on PE events, no-PE events by density rules ...
    'peeuk_fit_max_above_floor', 0.5); %... Syn components claim no-PE events within chi2(syn_claim_p), not those within claim_excl_pro_sd of a Pro basin and nearer Pro in PE:chl
cfg.sig.split.pe_pool_euk_unas = true;      %live: events with PE (has_pe) left Euk in the no-PE pool are unassigned (user call 13 Dec 2026); not in discrete_config
cfg.sig.syn_comp_min_chlSSC = 0.3;     %Syn components: chl:size above this (below the 0.6 detritus cut) ...
cfg.sig.syn_comp_rule = true;          %... if Syn-sized (syn_comp_max_size above the Syn reference) and clear of the no-chl band by syn_comp_min_above_band
cfg.sig.syn_comp_max_size = -0.9;
cfg.sig.syn_comp_size_cap = false;     %true: every Syn-spectrum component larger than syn_comp_cap_size is crypto-type PE (label 3), not Syn (on for preserved runs, discrete_config; EN608 01Feb2018(2) C030N09 PE); not tested live
cfg.sig.syn_comp_cap_size = 0; %log10 calibrated size above which a Syn-spectrum component is cryptophyte-type, not Syn (EN608 C030N09 false Syn at +0.69; EN617 C35N04 real Syn components to -0.43)
cfg.sig.syn_comp_min_above_band = 0.2;
cfg.sig.syn_comp_low = struct('min_chlSSC', -0.15, 'max_size', -0.9, 'max_dPEchl', 0.3, 'min_GL2_above_floor', 0.25); %live: dim Syn components below the cut (AR77 12Oct2023(4) Sample(21)); GL2 margin 0.25, was 0.5: AR77 12Oct2023(9) Sample(34) and 12Oct2023(4) Sample(45) PE-edge Syn (12 Dec 2026)
cfg.sig.euk_af_in_v2 = true;           %Euk autofluorescence PE:chl cut per file (euk_af_cut, shared with the discrete wrapper) ...
cfg.sig.euk_af_above_mode = 0.75;      %... cut = Euk PE:chl mode + this ...
cfg.sig.euk_af_min_peak = 0.1;         %... mode = lowest KDE peak of cell-like PE:chl at least this fraction of the highest ...
cfg.sig.euk_af_max_mode = -0.8;        %... and below this ...
cfg.sig.euk_af_min_n = 200;            %... with at least this many cell-like events ...
cfg.sig.euk_af_min_size = -1.0;        %... among events larger than this when there are enough
cfg.sig.euk_af_near_syn_mode = -1.6;  %... live: a mode above this (near Syn; Pro peaks -1.9 to -2.1 stay) is searched again with Syn left out of the peak threshold (AR92 14Aug2025 Sample(41)); not in discrete_config
cfg.sig.time_burst = struct('n_bins', 100, 'ratio', 4, 'junk_ratio', 2.5, 'junk_frac', 0.5, 'junk_chl_above', 0.5, 'z', 8, 'min_median', 20, 'edge_bins', 0, 'ext_z', 3); %live: time bins with far more events than usual are junk, left unassigned (AR92 14Aug2025(11) Sample(41)); not in discrete_config (junk_ratio 2.5 when >= junk_frac of the excess is events without chl, 27 Dec 2026 user call: EN608 31Jan2018B Sample(32) junk burst at 3x carried a GL2 trigger pile; Euk pulses, EN712 09Feb2024(1) Sample(20), keep ratio 4; live and preserved)
cfg.sig.time_gap = struct('on', true, 'max_frac', 0.2, 'z', 4, 'min_run', 2); %no-event gap inside a run: bins under max_frac x median and median - z sqrt(median), runs of min_run, between the first and last ordinary bins, out of the volume and counted as flow fault (assign_class_v2; user call 27 Dec 2026)
cfg.sig.slow_flow = struct('on', true, 'max_AH', 3, 'min_n', 5, 'fl_above', 0.5, 'guard', 1, 'exclude_file_above', 0.3, 'ssc_max_AH', 1.5, 'ssc_min_raw', 200, 'ssc_min_n', 20, 'ssc_min_run', 3); %live: time-burst bins where the fluorescent events' median FSC A/H is above max_AH (particles crossing 10-20x slower; AR29 23-29 Apr 2018) are handled as burst bins, and so are runs of at least ssc_min_run adjacent bins whose events with SSC-A and SSC-H above ssc_min_raw have median SSC A/H above ssc_max_AH (SSC fault and mild slow flow; Dec 2026); a file with more than exclude_file_above of its run time slow is excluded by default (AR29: the remaining bins of such files undercount Syn 4-6x against neighbouring files, up to 0.3 they agree). assign_class_v2; not in discrete_config
cfg.sig.time_break = struct('on', true, 'margin', 20, 'exclude_file_above', 0.5); %records that go wrong partway through a run (Time steps back; time_break.m): classify the events before the first backwards step less margin, the rest unassigned and their share of run time out of the volume; a run losing more than exclude_file_above of its time is excluded by default (kept share median 0.52 over 125 underway break files; user call 24 Dec 2026)
cfg.sig.late_start = struct('n_bins', 20, 'start_bins', 2, 'start_ratio', 0.05, 'min_plateau', 20, 'plateau_bins', 4, 'reach', 0.7, 'max_cut_bins', 14, 'chl_above', 0.3); %live: runs that start with particle-free fluid (sample arriving late, AR28B 03Apr2018A): events before the sample's front unassigned, their time out of the volume (assign_class_v2 late start); preserved runs skip it (time gate)
cfg.sig.start_transient = struct('win', 0.2, 'w', 0.25, 'ratio', 5, 'min_n', 30, 'bin', 0.02, 'end_ratio', 2, 'max_end', 0.4); %start-of-run transient (st_detect): BL3 x GL2 cells >= min_n events and > ratio x their second-half rate in the first win of the run; everything before the decay (flagged cells back within end_ratio x plateau) is cut as time-burst bins (unassigned, out of the volume); no decay by max_end: flag 2 for review, no cut. Live runs only (preserved runs have the time gate). AR28B/EN627 junk clouds, 16 Dec 2026
cfg.sig.time_drop = true; %live: classify only the events the time tests keep (bursts, slow flow, gaps, late start, start transient out of every step; time_drop.m; dev 30 Dec 2026)
cfg.sig.dim_euk_from_unassigned = false; %class 10 candidates also from unassigned events in the window (Dec 2026 test; off)
cfg.sig.syn_ref_max_size = -0.5;    %file's Syn reference from Syn-named events no larger than this (real Syn peak -1.5 to -0.75; broad large PE components named Syn otherwise move it) ...
cfg.sig.syn_ref_min_n = 20;         %... when there are at least this many (else all Syn-named events)
cfg.sig.syn_ref_min_n_small = 5;    %... but where all Syn-named events have a median size above syn_ref_max_size (a large PE component named Syn), from the small ones when at least this many, else the syn_*_default values (AR29 16Apr2018A Sample(9): reference size +1.2 took the Euks, Dec 2026)
cfg.sig.syn_ref_pe_min_n = 10;      %... and where that leaves the defaults (no small Syn-named events), small PE events with a Syn-type spectrum (GL2:GL3 above syn_min_GL2GL3, GL3 clear of its floor) and Syn-like PE:chl are named Syn and set the reference when at least this many (AR29 28Apr2018B Sample(38): real Syn in a crypto component, Dec 2026)
cfg.sig.syn_rel_from_ref = true;   %Syn-relative detritus cut (det_rel, pro_chlSSC_sd) from the Syn reference events, not all mixture Syn: rare-Syn files whose Syn label holds mostly particles (EN644 (1) C17N04, Dec 2026)
cfg.sig.syn_ref_pe_above_edge = true; %... those small PE events named Syn only above the chl trigger edge (AR29 C56N6 CHL: PE-only junk below the edge named Syn; 28 Dec 2026)
cfg.sig.syn_ref_above_edge = true;  %... from those clearly above the chl trigger edge (edge_pro_band) when there are that many (PE+chl trigger files)
cfg.sig.catchall_crypto_spectrum = true; %catch-all cryptos (3, 4) need a crypto-type spectrum, as the main crypto rule (Syn clumps took crypto neighbours in AR77 11Oct2023(12) Sample(43))
cfg.sig.syn_clump_max_PE_above_syn = 1.5; %Syn clump (11) PE (GL2, BL2-estimated where GL2 saturates) at most this above the file's Syn median GL2 (log10, ~30 Syn; MV418N01 clumps up to 1.29). EN644 23Aug2019f Sample(22): 16 events at 1.78 (~60 Syn) with crypto neighbours were class 11 (Dec 2026)
cfg.sig.syn_clump_any_neighbour_min_PE = 0.3; %catch-all: unassigned events meeting the class-11 rules become Syn clumps whatever their neighbours when PE is more than this above the file's Syn (log10, ~2 Syns; below it one Syn's PE on a large particle stays Syn on particle; 0 = off, clumps only from crypto neighbours). TN368 preserved(1) C02N12: 58 between Syn and the clumps left unassigned. Hold-outs: 8,537 live (344 files) and 11,536 preserved (299 runs) unassigned -> 11, nothing else changed (step 18, Dec 2026)
cfg.sig.catchall_crypto_margin = 0.1; %catch-all events with crypto neighbours less than this above the crypto cut in BL2:GL3 (log10, relative as crypto_dB_cut) that meet the other crypto rules are cryptos, not Syn clumps (AR70B 17Nov2022(40) Sample(37): crypto cloud over the cut; AR77 clumps 0.33 above it). 0 = off (Dec 2026)
cfg.sig.catchall_syn_clump_class = 11; %catch-all events with crypto neighbours but a Syn-type spectrum and Syn PE:chl (Syn clumps: PE and chl ~4-5x a Syn on the Syn line, ~1.5 log10 larger): 11 = Syn clump, 0 = leave unassigned
cfg.sig.noblue_on = true;           %split Syn (laser dropout): pairs merged (green part flag 6); unpaired green parts flag 7 (Syn-like, separate Syn count) / 9; unpaired blue parts flag 8 ...
cfg.sig.noblue_min_GL2BL2 = 1.5;    %... raw log10 GL2-A minus BL2-A above this (Syn 0.4-0.9; EN661/EN649 dropouts 1.5-3.5; other held-out files: 0 at the 95th percentile, at most 282)
cfg.sig.noblue_max_SSCW = 30;       %... and SSC-W below this (raw; Syn ~200) ...
cfg.sig.noblue_max_BL3W = 50;       %... and BL3-W below this (Syn ~270; in the EN661 episode dropout widths spread 0-50)
cfg.sig.noblue_syn_GL2_above = 1;  %unpaired Syn-like green parts (flag 7, separate Syn count): Syn-type GL2:GL3 and GL2 no more than this above the file's Syn median; other dropouts flag 7
cfg.sig.nogreen_min_BL2 = 3.5;      %blue-laser part of a split Syn (unpaired: flag 8, not counted): raw log10 BL2-A above this ...
cfg.sig.nogreen_min_BL2BL3 = -0.8;  %... BL2-A minus BL3-A above this (Syn ~+0.7; Euks ~-2) ...
cfg.sig.nogreen_max_GL2W = 50;      %... GL2-W below this (Syn ~260), and GL2-A below BL2-A by more than noblue_min_GL2BL2
cfg.sig.dropout_min_split = 20;     %split Syn are merged (and leftover parts flagged) only where at least this many pairs are found: a blue part ...
cfg.sig.dropout_pair_dt = 1;        %... followed within this many Time units (1 ms; both parts carry the same Time stamp) ...
cfg.sig.merge_min_GL2BL2 = 1.0;     %... by an event with raw GL2-A above BL2-A by more than this ...
cfg.sig.split_min_GL2 = 3;          %... and raw log10 GL2-A above this (also for unpaired green parts)
cfg.sig.split_v2019 = struct('BL2_below_syn', 0.2, 'min_pair_frac', 0.5, 'max_green_per_pair', 20); %split Syn before Aug 2019 (PE on file GL1, read through ref.chan): blue-part BL2 floor BL2_below_syn below the file's green-PE Syn median raw BL2-A when below nogreen_min_BL2 (EN617 Syn ~2.5), and merge only where pairs are >= min_pair_frac of blue parts (chance pairs in dense RB1904/TN368/AR29 files 0.05-0.45) and green parts <= max_green_per_pair x pairs (PE-triggered TN368 files 235-1,770). Current layout unchanged. SPLIT_SYN.md (Dec 2026)
cfg.sig.greenloss = struct('on', true, 'min_n', 100, 'min_frac', 0.005, 'max_frac', 0.8, 'max_pair_frac', 0.2, ... %green-laser signal loss (step 27, AR98A 7 Nov 2025): a file with at least min_n blue parts (blue_part test), min_frac to max_frac of blue parts + green-PE Syn ...
    'syn_min_GL2BL2', 0.2, 'max_med_diff', 0.3, 'syn_sd', 3, 'min_sd', 0.1); %... (raw GL2-A > split_min_GL2 and GL2-A - BL2-A > syn_min_GL2BL2), split pairs < max_pair_frac of its blue parts and blue-part median raw SSC-A and BL3-A within max_med_diff of those Syn: at the end, blue parts within syn_sd robust SDs (at least min_sd) of the file's other Syn in size, chl and BL2:BL3 are Syn (class 2, type 9); no other event changes
cfg.sig.syn_ref_spec_min_n = 20;    %Syn reference PE:chl from those with a measured Syn-type spectrum (GL3 clear of floor, GL2:GL3 > syn_min_GL2GL3) when at least this many
cfg.sig.syn_ref_group_spec = true; %Syn reference from the spectrum-tested Syn when the reference group as a whole (GL3 10x above floor) has GL2:GL3 below syn_min_GL2GL3 (AR28B 03Apr2018 C003N07 preserved, 27 Dec 2026)
cfg.sig.syn_ref_group_max_GL2GL3 = Inf; %... or above this (off live; preserved: discrete_config)
cfg.sig.syn_PEchl_default = -0.2;  %used when a file has no Syn
cfg.sig.syn_size_default = -1.24;
cfg.sig.syn_BL3_default = 0.23;    %... Syn chl and spectrum (median of 39 held-out live runs, Nov 2026)
cfg.sig.syn_GL2GL3_default = 0.35;
cfg.sig.syn_rescue = true;         %no component named Syn: events near these defaults with a Syn PE spectrum start as Syn (rare Syn; assign_class_v2) ...
cfg.sig.syn_rescue_min_n = 20;     %... if there are at least this many
cfg.sig.pro_max_SSC = -1.44;        %smaller than Syn (fixed limit, used only where a file has no Syn component; Pro components are otherwise judged against Syn, below)
cfg.sig.pro_min_size_below_syn = 0.1; %Pro component size at least this far below the Syn components' (real Pro 0.12-1.0 below in 108 Pro-setting files; fall Pro 0.15-0.5 below)
cfg.sig.pro_max_size_abs = -1.15;   %... and Pro component size no more than this (largest real Pro cluster in the 108-file survey: -1.25)
cfg.sig.pro_max_size_below_syn = 1.1; %... and no more than this far below (tiny high-chl artifacts 1.2-1.5 below: AR104 23Oct wPro(9), AR79)
cfg.sig.pro_max_AH_above_ref = 0.2; %Pro-setting files: chl pulse shape log10(BL3 A/H) no more than this above the file's reference (median of small PE-bearing events, mostly Syn: their 99th percentile is 0.06-0.15 above); wider-pulse faint signals (0.3-0.4) are not Pro and stay out of the mixture fit
cfg.sig.pro_AH_sd = 4;             %... and Pro A/H no more than this many SDs (narrow-side spread) above the Pro median (summer Pro: broad A/H, spread ~0.1)
cfg.sig.pro_AH_valley_depth = 0.5; %... unless Pro A/H has a separate wide group above the fixed cut (valley below this x the smaller peak): cut at the valley, spread from the narrow group (wide group not Pro, user call 13 Dec 2026, AR104)
cfg.sig.pulse_ref_size_above = 0.5; %... reference events no larger than syn_size_default + this
cfg.sig.pro_max_chlSSC_above_syn = 0; %Pro component chl:scatter below the Syn components' (real Pro 0.1-1.0 below; the tiny artifacts at or above Syn)
cfg.sig.pro_max_BL3 = -0.3;        %dimmer than Syn and Euks
cfg.sig.pro_GL2_above_euk = 0.3;   %Pro have no PE: GL2 no more than this above the file's Euk median GL2 (noise level) ...
cfg.sig.pro_GL2_default_above_floor = 1.5; %... or above the GL2 floor when a file has too few Euks (AR92: Euk GL2 ~1.1-1.2 above floor)
cfg.sig.pro_GL2_sd = 4;            %... and more than this many robust SDs above the Pro cluster's median GL2
cfg.sig.pro_chlSSC_sd = 4;         %Pro fail the detritus chl:size cut only if also this many robust SDs below the Pro cluster's median chl:size
cfg.sig.pro_max_sd_BL3 = 0.4;       %Pro component must be compact in chl (SD; real Pro 0.09-0.29 over 14 Pro files, spurious AR95 cluster 0.50)
cfg.sig.pro_max_chlSSC_below_syn = 1; %Pro component chl:scatter no more than this below the Syn components' (real Pro 0.1-1.0 below over 108 Pro files; AR95 19Oct AltPro(30) false group 1.1-1.2)
cfg.sig.pro_chlSSC_edge_start = 0.2; %... that limit holds for components within this of the chl trigger edge (BL3 mean); further above it grows ...
cfg.sig.pro_chlSSC_edge_slope = 0.5; %... by this per log10 unit of height above (edge + start) ...
cfg.sig.pro_max_chlSSC_below_syn_far = 1.3; %... up to this (AR79 10Nov Pro(14): real Pro 1.03 below Syn, 0.55 above the edge; AR95 19Oct AltPro(30) false group 1.13 below, 0.20 above)
cfg.sig.pro_max_sd_size = 0.45;     %Pro component size spread (robust SD of its narrow-pulse events) no more than this (real Pro 0.10-0.38; EN727 C19N13 false column ~0.5)
cfg.sig.pro_sd_one_sided = true;      %component spreads near the SSC or chl edge also taken from the side away from it (larger of the two; Dec 2026)
cfg.sig.pro_sd_trunc_win = 0.4;      %... for components whose mode is within this of the edge
cfg.sig.pro_sd_one_sided_dims = 1;    %... in size only (1; 2 = chl): one-sided chl rejected the trigger-cut bottom slice of a Pro cluster (AR82A 09Apr Pro(1), 436 Pro)
cfg.sig.pro_slice_size_tol = 0.25;  %a Pro candidate failing only the chl:scatter limit is still Pro if an accepted Pro component is within this in size and brighter in chl (the cluster's bottom slice at the chl trigger); also a Syn-sized candidate (within pro_min_size_below_syn of Syn, no larger) next to an accepted Pro component

cfg.seed = 1;                %random seed for the GMM fits (assign_class_v2, assign_class_discrete)
cfg.gmm_K = 3:9;
cfg.gmm_max_fit = 10000;
cfg.gmm_cache_dir = '';       %development runs only: folder for cached main mixture fits (assign_class_v2; README 'Fit cache'); empty = no cache (process_cruise)
cfg.outlier_p = 0.999;
% catch-all: unassigned events with cell-like PE or chl take the majority class of
% this many nearest assigned neighbours (standardized size, chl, PE, BL2, GL3)
cfg.sig.bead_ev = struct('on', true, 'pops', [1 2 3], 'tol', 0.15, 'shell', 0.45, 'min_n', 3, 'min_ratio', 1, 'min_chans', 5, 'ceiling_within', 0.05, 'chans', {{'SSC' 'BL2' 'BL3' 'GL2' 'GL3' 'GL4'}}); %carried-over 0.5, 1 and 6 um calibration beads stay unassigned: events at the bead position on every channel (saturated where the bead is at the ceiling), when they form a spike (EN608 C015N03 PE, Dec 2026)
cfg.sig.catchall_k = 10;
cfg.sig.catchall_euk_chl_prc = 1;        %catch-all Euks need chl above this percentile of main-rule Euk residuals about their chl-size line
cfg.sig.cell_PE_below_syn = 0.5;   %PE like a cell: GL2 no more than this below the file's median Syn GL2 (~1/3 of a Syn)
cfg.sig.catchall_max_ref = 30000;   %subsample of assigned events used as neighbours


% Syn spectral subtypes (Nov 2026, syn_spectral_types.m): the bead-normalized
% excitation ratio BL2-GL2 (PE excited at 488 vs 532 nm, a PUB:PEB proxy) has
% modes that recur across 20 cruises, 2020-2026: -0.23 (every file), 0.00 and
% +0.45 (summer/fall only); troughs at -0.10 and +0.19. Labelled per event in
% info.syn_type for Syn (2), Euk with Syn (5) and Syn on particle (8).
% Nov 2026 (output/syn_type_d): a fourth mode at -0.48 below the old A, with PE:chl
% ~0.3 above it and the same emission ratios, on the fresher northern shelf
% (AE2426: 4.5% of Syn in 41% of files; AR77; also EN657, EN712, EN715, EN727, AR95).
% Types are now lettered in order of BL2-GL2 (old A/B/C became B/C/D):
% 1 = A (-0.48), 2 = B (-0.23), 3 = C (0.00), 4 = D (+0.45),
% 9 = spectrum not usable (BL2 or GL2 saturated or near floor), 0 = other classes.
% Type-A edge by brightness b = min(BL2, GL2) above floor. In dim Syn the ratio is
% noisy: summer Syn (mostly 1.5-2.25 above floor) spread type B below -0.40 (39-64%
% of events at b 1-1.25, ~0 above 2.5), 2-7% of all Syn, while real type A keeps a
% flat share when bright. So the first edge holds for b >= syn_typeA_min_above_floor
% and moves left by syn_typeA_dim_slope per log10 below it (-0.50 at b 1.75, -0.60
% at 1.5). Files grouped by bright type A (10 cruises, ~2,000 files): type A kept
% 0.90, false A 0.64% of Syn; a fixed limit (dim events never A) kept 0.77 at 0.28%
% (summer type A is dim: EN706, EN720, AR92 inshore). A PE:chl check was tried first
% and dropped: type A PE:chl is +0.3 above B in AE2426/AR77 but only 0-0.07 above it
% in summer type A (AR92, EN687) and in preserved samples
cfg.sig.syn_type_edges = [-0.40 -0.10 0.19];
cfg.sig.syn_type_names = {'A (lowest PUB:PEB)' 'B (low PUB:PEB)' 'C (mid)' 'D (high PUB:PEB)'};
cfg.sig.syn_typeA_min_above_floor = 2; %type A: first edge where min(BL2, GL2) is at least this far above its floor (log10) ...
cfg.sig.syn_typeA_dim_slope = 0.4;     %... edge this much further left per log10 below that
cfg.sig.syn_type_min_above_floor = 1; %BL2 and GL2 at least this far above their floors
% Per-file mixture typing (Nov 2026; syn_type_mixture, prototype output/syn_type_d/
% mix_proto4.m). The windows above count the noisy tails of dim Syn as neighbouring
% types (summer files: 5-7% "type A", all B spread) and call any shoulder a type. The
% mixture fits types A-D along BL2-GL2 per file, with the noise width set by
% brightness (mean of BL2 and GL2 above floor; band widths fitted jointly over 1,858
% files), and keeps only the types the file needs. Summer type A share 0.1-0.6% (was
% 5-7%), AE2426 2.7% (unchanged), type A kept in AE2426 194/301 files and AR92 inshore.
% Events whose most probable type has posterior below pmin get code 5 (ambiguous):
% 3-6% of Syn in bright-Syn cruises, 22-34% in dim summer cruises. Files with fewer
% than min_n typed Syn (class 2) use the windows and sloped edge above
cfg.sig.syn_mix.on = true;
cfg.sig.syn_mix.min_n = 500;          %typed class-2 Syn needed for the mixture (else windows)
cfg.sig.syn_mix.mu0 = [-0.48 -0.23 0.00 0.45]; %type positions A-D ...
cfg.sig.syn_mix.win = [0.12 0.10 0.10 0.12];   %... each may move this far per file
cfg.sig.syn_mix.sgrid = 0.03:0.01:0.08;        %intrinsic sd of each type per file (wider ones swallowed neighbours)
cfg.sig.syn_mix.band_edges = [1 1.25 1.5 1.75 2 2.25 2.5 2.75 3]; %brightness bands (mean of BL2, GL2 above floor) ...
cfg.sig.syn_mix.band_sd = [0.377 0.21 0.21 0.175 0.13 0.10 0.085 0.07 0.065]; %... total sd of a type in each (last: >= 3), joint fit
cfg.sig.syn_mix.s0ref = 0.06;         %typical intrinsic sd inside band_sd (noise = band_sd^2 - s0ref^2)
cfg.sig.syn_mix.alpha = 200;          %band weights pulled toward the file's weights by this many pseudo-events
cfg.sig.syn_mix.pen = 30;             %drop a type while that costs less than pen*log(n) in log-likelihood
cfg.sig.syn_mix.c_min = 0.05;         %... but a type is always kept when dropping it costs at least c_min*n (per-event gain). pen*log(n) alone grows far slower than the cost, so files of 500-2,000 Syn lost real types that bigger files of the same water keep (AR29: C, ~35% of Syn, dropped in 65% of mixture files; EN627/AT46 C in 74%). 24 cruises (output/syn_type_d/mix_rule_test, syn_h tables): c 0.05 keeps C in 98-100% of files there, keep-set changes between consecutive files fall (AR29 21% -> 7%, EN661 17% -> 5%), adds real type A modes in fall cruises (AR31A, AR95, AR104, ~4% of Syn, a separate -0.50 mode), big files unchanged (AE2426, EN644, EN655, AR92). User pick 23 Dec 2026 (0.05 over 0.1)
cfg.sig.syn_mix.wmin = 0.01;          %... and always below this share ...
cfg.sig.syn_mix.shoulder_max = 0.10;  %... or below this share with its position pinned at the limit next to a kept type
cfg.sig.syn_mix.bg_mu = 0.1; cfg.sig.syn_mix.bg_sd = 0.5; cfg.sig.syn_mix.bg_max = 0.05; %broad outlier component, at most bg_max per band
cfg.sig.syn_mix.pmin = 0.8;           %type assigned where its posterior is at least this; else code 5 (ambiguous)
cfg.sig.syn_mix.xbins = -1:0.02:1.2;  %ratio bins of the fit
% BL2 590/40 period (run date before crypto_abs.bl2_590_until, 1 Jul 2018: EN608, AR28B, AR29;
% 575/36 from EN617). Syn PE emission peaks near 570 nm, so 590/40 passes less of it; the
% broad-emission beads do not see the swap (PT BL2 voltage flat 335-338 V Jan-Oct 2018), so the
% bead calibration cannot correct it. Bright class-2 Syn, 40 files per cruise
% (output/syn_type_d/bl2_590_scan): peaks B/C/D -0.37/-0.17/+0.255, troughs -0.26/-0.005, vs
% -0.22/0.00/+0.41..0.48 and -0.10/+0.16 with 575/36 (EN617, AR31A, EN627, EN649). Not the PE
% voltage: EN617 files still at PE 300 V peak at -0.18. All modes move (+0.15 B, +0.17 C, +0.19 D),
% so the typing settings go into 590 units by x590 = (x - a) / b (nominal = a + b * x590, fits all
% three peaks and both troughs within 0.02): positions A-D -0.60/-0.37/-0.16/+0.25, edges
% -0.53/-0.25/+0.02. Position windows and intrinsic widths scale by 1/b; band noise (measurement
% noise of the ratio as measured) and the dim type-A bend stay. Before this, the B mode sat
% between the A and B windows and was typed A or B file by file (EN608 01Feb2018A, user, 23 Dec 2026)
cfg.sig.syn_type_590 = struct('on', true, 'a', 0.173, 'b', 1.088);
