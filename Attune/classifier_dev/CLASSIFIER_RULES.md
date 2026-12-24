# Attune classifier rules (as of 1 Dec 2026, step 9)

Each class as the code assigns it now, after classifier review steps 1–9 (`CLASSIFIER_REVIEW.md`). The README is the development log: it gives the evidence and the history of each rule. Rules that were tried and removed are in `RETIRED_RULES.md`. Setting names are `cfg.sig` fields in `classifier_config.m`; the preserved settings in `discrete/discrete_config.m` start from it and change some values.

Codes, names, colours, table columns and scoring groups are in `class_scheme.m` at the Attune root.

## Classifiers

| Runs | Function | Settings |
|---|---|---|
| Live (underway) | `assign_class_v2` | `classifier_config` |
| Preserved phyto (`phyto_CHL_SSC`, `phyto_CHL_SSC_pro`, `phyto_PE_SSC`) | `discrete/assign_class_discrete`, which calls `assign_class_v2` and then adjusts | `discrete_config` |
| Preserved SYBR (`hbac_SYBR_SSC`) | `discrete/assign_class_hbac` | `discrete_config` (`cfg.hbac`) |

## Features

All channels are put on a bead-relative log10 scale (`attune_features`; same-day lab beads for preserved runs).
- **size:** SSC, switching to scatter through the OD2 filter (GL1) for large particles.
- **chl:** BL3, merged with GL4 where BL3 saturates (`chl_fill`, 18 Dec 2026). **PE:** GL2 (GL1-H before Aug 2019; channel map from `attune_config`).
  - **Why:** BL3-H saturates in Pro-setting runs (AR95 BL3 at 400 V, ceiling 2.27 log) and in AR104 regular runs (410 V, from ~6 µm): 0.6–1.2% of the events, mostly large Euks. With chl capped, every rule reading chl, PE:chl or chl:size saw them wrong.
  - **How:** right after the features, BL3 is fitted on GL4 (680/40, green laser) by a robust reduced-major-axis line through the file's no-PE events with neither channel saturated (at least `min_n` 50, r ≥ `min_r` 0.7; every surveyed file: BL3 = 0.4–0.6 + 0.91–0.97·GL4, r ≥ 0.94). Saturated events take the line's value, never below the capped BL3. Every rule then uses this merged chl; `BL3_raw` keeps the measured value.
  - **No-PE events only:** GL2 − GL4 below `max_GL2GL4` (−2), with GL2 unsaturated. PE cells (Syn, cryptos, clumps) lie on their own branch: green light excites PE, which passes energy to chl, so GL4 reads ~0.8 log high for their chl. Euks sit at GL2 − GL4 of −4 to −2, PE cells above −2. Saturated PE cells, and events with BL3 and GL4 both saturated, keep the capped BL3.
  - **Soft clipping and the line near the top** (`soft_frac`, `top_window`; v2 2026-12-19e, discrete 2026-12-19d):
    - BL3-H compresses before it clips: on AR95 (78 files, ~105k no-PE events) measured chl leaves the GL4 line from about 0.89–0.91 of the channel maximum, ending ~0.08 log low, and events pile up there (16,174 in the bin just below the ceiling, 794 just above after the fill). Events at or above `soft_frac` (0.9) of the maximum now count as clipped: they are left out of the fits and take the larger of measured and predicted chl. That closed the gap seen above the ceiling in the filled cytograms.
    - BL3 against GL4 is not straight in every file. AR104 flattens near the top (7 of 40 files bend more than 0.1 log below the clipping zone, AR95 1 of 73); in some files two groups with different chl:GL4 share one line (slope 1.5–1.6, areas do not bend), in others large cells truly carry less BL3 per GL4 (areas bend too). The whole-range line ran up to ~0.2 log high at the ceiling (AR104 22Oct2026 wPro(2) Sample(50)).
    - So the fill line is refitted (OLS) through reference events whose whole-range prediction lies `top_window` (1) to `top_gap` (0.1) log below the clipping level: used if at least `top_min_n` (100) and its slope is 0.7–1.05 × the whole-range slope; otherwise the whole-range slope through the window's median; otherwise the whole-range line. The class 4/5 offsets are taken over the top 1 log too.
    - Pseudo-ceiling test (ceiling lowered 0.5 log, fit below, predict above): window line median −0.01 log on AR95 and AR104, no file off by more than 0.1; whole-range line +0.02 (AR95) and +0.13 (AR104, 32 of 40 files off by more than 0.1). Lowered 1.0 log both are about +0.01 (AR95) / +0.06 (AR104).
    - Against 19b: 246 events change class on AR95 (0.015%) and 391 on AR104 (0.06%), mostly class 12 ↔ Euk through class 12's group rule (AR95 class 12 −80, AR104 −60), AR104 class 5 −54. Live hold-out: medians unchanged (T 0.971, L1 0.941, L2 0.968), no pass/fail changes, largest per-file change 0.0008. Preserved hold-out (405 runs): GL4-filled events 1,027 → 1,436, 380 class changes in 20 runs; 351 of them are AR92 C12N02 CHL losing all its Pro to the preserved large-Pro rule (`large_pro`), whose group separation sits on `lp_min_sep` 2.5 (2.78 → 2.49; with the old fill 2 of 20 random starts also fail). That knife-edge is the large-Pro rule's, not the fill's. Fixed in discrete 2026-12-19e (see Pro, large bright Pro).
  - **Classes 4 and 5: own fill after classification** (`chl_fill.pe_on`, 19 Dec 2026): saturated high-PE cryptos (class 4) and Euks with Syn (class 5) are PE cells, so the early fill leaves them at the ceiling. Once the classes are final, each class gets its own fit through its unsaturated events within `chl_fill.pe_window` (2.5 log) of the BL3 ceiling (at least `min_n`, correlation at least `min_r`). Cryptos: BL3 on GL4 and BL2 (blue-excited PE, on scale where GL2 saturates). Class 5, and cryptos with BL2 saturated: the file's no-PE line shifted by the class's median offset from it. Never below the capped BL3. It changes chl (and PE:chl, chl:size) only, never a class; their class rules work on PE and the PE spectrum.
    - Why these fits (AR95, 78 files, ceiling lowered 0.5 / 1.0 log, predicted minus measured BL3): cryptos GL4+BL2 median −0.015 / −0.022 log, 90% within 0.07 / 0.12; class 5 shifted line −0.04 / −0.05, 90% within 0.15 / 0.17 (the no-PE fill +0.03, 0.13 / 0.14). One line for both classes put class 5 chl 0.24–0.42 log low. GL2 in place of BL2 is saturated in 95% of saturated cryptos (BL2 in 18%).
    - AR95 (same 78 files): 2,782 of 2,910 saturated cryptos filled (2,346 from GL4+BL2), median 0.25 log above the ceiling (90% within 0.46); 155 of 195 class 5, median 0.30. Unfilled: bead-check runs and Pro runs with too few cryptos to fit. Classes identical with and without the fill. Preserved hold-out (405 CHL/PE/Pro runs): 12 runs have filled events (140, 129 of them in Pro runs), and no class changes in the preserved wrapper.
    - Not tested: whether the brightest cryptos (beyond the fit's BL2 range) follow the same relation.
  - **Validation (tag 2026-12-18b against 18a, which filled GL4 chl only inside class 12 and large_euk):**
    - AR95, all 3,603 files: 192k of 243k saturated events filled. About 0.01% of events change class, about half of them with unchanged chl: the mixture fit sees the filled values, so dim Euks at the edge of the cloud shift, e.g. 77 Euk → unassigned in AltPro(21) Pro(5).
    - Class 12 flickers at `max_valley_ratio`: 25 files lose it and 20 gain it, of about 1,780. In 19Oct2025 AltPro(30) Euk(15) the ratio went from 0.294 to 0.3125, about one event more in the valley. This is not an effect of the ceiling.
    - large_euk fires 19,231 → 16,110 times in the AltPro period, while total Euk rises; the main classifier keeps more large cells itself.
    - Live hold-out: median agreement unchanged in T, L1 and L2, no file changes pass/fail, largest change in one file ±0.0025.
    - Preserved hold-out: no set mean moves more than 0.0002, and 37 of 399 runs change counts, by at most ±0.006 in agreement.
- **chl:size** = BL3 − size; **PE:chl** = GL2 − BL3.
- **PE spectrum:** GL2:GL3, and BL2:GL3 (blue- vs green-excited PE), which stays on scale where GL2 saturates. Spectral tests use BL2:GL3 relative to the file's Syn wherever BL2 and GL3 are usable.
- **Trigger edges:** where events pile up just above each trigger, per file.

References are per file: the Syn reference (centre of the checked Syn), the Euks' chl:size and chl-size line, and the Pro GL2 ceiling. A reference set needs at least `min_ref_n` (50) events, or the rule falls back as noted below.

## Order in `assign_class_v2`

1. **Split Syn (laser dropout):** where a file has at least `dropout_min_split` pairs, blue and green parts of one Syn recorded as two events are merged (flags 6–9). Before Aug 2019 (`split_v2019`): PE read from file GL1, blue-part BL2 floor 0.2 below the file's Syn median when below 3.5, and a merge needs at least half the blue parts paired and at most 20 green parts per pair. Episodes, handling and how splits differ from green-laser loss: `SPLIT_SYN.md`.
   - **Green-laser signal loss** (`greenloss`, step 27, live only): where a file has at least `greenloss.min_n` (100) blue parts (bright PE under blue, Syn-like BL2:BL3, GL2 far below BL2), they are `greenloss.min_frac` (0.5%) to `greenloss.max_frac` (80%) of blue parts plus green-PE Syn, split pairs are fewer than `greenloss.max_pair_frac` (20%) of them, and their median SSC and chl are within `greenloss.max_med_diff` (0.3 log10) of the green-PE Syn's, the blue parts go through the fit and rules as usual, and at the end those within `greenloss.syn_sd` (3) robust SDs of the file's other Syn in size, chl and BL2:BL3 become Syn (class 2, type 9), whatever class they had. No other event changes (leaving the blue parts out of the fit moved the mixture in AR104 files). The others keep their class (flag 8 where the merge left them unpaired). AR98A 7 Nov 2025: Syn kept SSC, chl and blue PE but lost every green-laser signal, up to 4,677 per file with only 0–26 pairs; AR104 23 Oct 2026, up to 1,306 per file. The loss is size-dependent (about 29% of Syn-sized events, ~5% of small cryptos, none of the large cells, whose GL1 sizes are intact), so only Syn are recovered; the few small cryptos that lost green PE stay where the rules put them (usually Euk without PE).
2. **Pigment present** (`has_chl`): chl clear of its trigger edge, or PE clearly present. Split parts and the capped trigger-noise pile are left out of every rule.
   - **Time bursts and late starts** (`time_burst`, `late_start`): a stretch of the run with many times the usual event rate (junk passing through), or the start of a run before the sample arrived (late start, live only), is left out of every rule and unassigned, and its share of the run time comes out of the analyzed volume (`TimeBurst_frac`, `LateStart_frac`). With `burst_first` (live, 15 Dec 2026), when any are found the file is classified again with those events also left out of step 1 and the Euk autofluorescence PE:chl cut, so junk decides nothing.
   - **Slow flow** (`slow_flow`, live, v2 2026-12-23d): on the 100 time-burst bins, a bin is slow when the median FSC A/H of its fluorescent events (chl or PE present) is above `max_AH` (3); bins with fewer than `min_n` (5) of them take the state of the nearest bins with enough (slow when both sides are slow), and one `guard` bin on each side joins. Slow bins are handled as time-burst bins (unassigned, out of every rule, time out of the volume, inside `TimeBurst_frac`); `class_meta.slow_flow_frac` is their own share. A file above `exclude_file_above` (0.3) slow is excluded by default (review page; tables to follow). AR29 23–29 Apr 2018: particles crossed 10–20× slower (FSC A/H 5–20 against 1.1–1.3; ~11,000 of ~305,000 bins, few in between); the fluorescent-event rate was 0.27–1.93× the same file's normal bins, SSC read +0.2–0.3 log, GL1:GL3 +0.15, the Syn PE ratio shifted, and Syn split into blue and green events. The normal bins of files up to 30% slow match neighbouring files (Syn per volume, log10 median ±0.01); above that even they undercount 4–6×. Preserved runs: measured and shown on the review page only (`act` false).
   - **Start-of-run transients** (`start_transient`, `st_detect`, live only, 16 Dec 2026): junk that fills its own part of chl vs PE at the start of a run and fades (carryover, debris or cells shaken loose when flow starts; AR28B, EN627). The burst test looks at the whole-run rate, so a small cloud is missed there. Here the run is split into BL3 × GL2 cells (0.25 log, 3×3 smoothed); a cell is flagged when it has ≥ 30 events in the first 20% of the run and > 5× its second-half rate. The cut is the first 2% bin from which the flagged cells stay within 2× their plateau rate. The whole run before the cut, not only the flagged cells, is added to the time-burst bins: unassigned, out of every rule and out of the volume (inside `TimeBurst_frac`; `class_meta.start_transient_frac`), so there is no bias from real cells in the flagged cells. No decay within 40% of the run (a step change, not a transient): no cut, `start_transient_flag` 2 for review. AR28B/EN627/EN617/AR92 check: cuts 362 of 391 runs with a start excess (median 6–8% of the run), 1 of 299 others; class counts per volume median 0.99–1.00×.
3. **Gaussian mixture** on pigmented events in [size, BL3, PE:chl, GL2:GL3], K by BIC (`gmm_K` 3–9, seed `cfg.seed`).
4. **Components named** from their means:
   - chl:size below the detritus cut → none;
   - PE with a Syn spectrum (GL2:GL3 above `syn_min_GL2GL3`, or GL3 too dim to read) → Syn;
   - PE, other spectrum → PE euk;
   - dim, no PE, compact in chl, in a Pro-setting file → Pro candidate, then judged against the file's Syn (size, chl:size, size spread);
   - else → Euk.
5. **Events assigned** to their component; outliers (Mahalanobis, `outlier_p`) stay unassigned.
6. **Event-level checks:** Syn check, Euk checks, Pro checks, PE euks and their split into 3/4/5, class 6, Syn on particle.
7. **Catch-all:** unassigned cell-like events take the majority class of their nearest assigned neighbours (`catchall_k` = 10) in [size, chl, PE, BL2, GL3]. It only proposes; the event keeps the class only if it meets that class's rules. It never adds Pro.
8. **Post-steps:**
   - Euk-with-Syn PE floor, detected PE (preserved), Syn clumps, PE shift to class 6 (preserved);
   - Pro in files run without Pro settings;
   - class 10;
   - the per-file Euk chl:size cut (`euk_chl_cut`).
9. **Final rule check** (`class_rules`): every event, whatever route gave it its class, must meet that class's rules, or it is unassigned.
   - **Large cells** (`large_euk`, live only, 17 Dec 2026), after the check: unassigned large pigmented events join the Euk group (below, 1 Euk).
10. **Labels** (`class_labels`): Syn types and flags from the final classes.

## Classes

### 0 Unassigned

Events with no class. Some carry a flag (below).

### 1 Euk (no PE)

- **Routes:** Euk components; Syn-check rejects without Syn-like PE; the catch-all; large cells (`large_euk`, live).
- **Rules:**
  - Pigment present.
  - No smaller than Syn − `euk_min_size_below_syn` (0.5); Euks smaller than the Syn peak must be brighter in chl than Pro.
  - Not Pro-like (small, dim, no PE).
  - No Syn-like PE: where PE is detected, PE:chl is more than `syn_PEchl_tol` below Syn.
  - chl:size above the file's Euk cut: the looser of (Euk median − `euk_chlSSC_tol`) and the midpoint toward the non-phyto particles.
  - Not below the Euk chl gap at the trigger edge. The gap is the deepest density minimum (KDE of small no-PE chl) between the trigger pile and the Euk peak with density under `euk_gap_frac` (0.1) of the peak, or under `euk_gap_frac_shallow` (0.45) when the Euks below it are smaller than those up to `euk_gap_shallow_window` (0.5) above it by more than `euk_gap_shallow_size_below` (0.5) in median size (the edge of the noise pile, not a low-chl cluster of small Euks). In runs without Pro settings (`euk_gap_mid_cluster`, live only, Dec 2026) no gap is taken above a separate density peak lying more than `euk_gap_pile_max_above_edge` above the trigger edge and `euk_gap_rise` x the gap density: that gap would sit above a small-Euk cluster, not the pile (EN617 21Jul2018B Sample(45)-(83)).
- **Catch-all Euks** also need chl no lower than the main-rule Euks (`catchall_euk_chl_prc` percentile of their residuals about the chl-size line); preserved runs: that floor is no lower than the median residual minus `catchall_euk_floor_sd` (3) robust SDs. Preserved runs: catch-all Euks below the main-rule Euks' median chl also need PE:chl no more than `catchall_euk_pechl_sd` (4) robust SDs above the main-rule Euks' median (the PE-triggered background slab, EN608 C015N03 PE).
- **Preserved, in-between PE band (`euk_mid_pe`, CHL and PE runs):** three groups are fitted to the Euks in [chl:size, PE:chl]. The group with the highest PE:chl is unassigned when it is narrow in PE:chl (SD ≤ 0.15), holds 3–50% of the Euks, sits at least 0.6 above the other groups in PE:chl and 0.18 below them in chl:size, is within 1.2 of the Syn median PE:chl, and its median GL2 is no more than 0.2 above the other Euks'. It is a line between the Syn and Euk lines in PE vs chl, just under the PE cut, mostly hand-none (EN655 (1) C01N11 / C07N13 PE, EN668 (1) C001N15 PE). Upper groups with brighter PE are hand Euk (EN688 C10N21 CHL, OTZ C06N24) and are kept. Test bed (399 runs): fires in 11; unassigns 1,829 hand-none, 319 hand Syn, 164 hand Euk (103 in EN668 C001N15, the bright end of the band line).
- **Per-file Euk chl:size cut** (`euk_chl_cut.m`, settings `euk_chl.*`). Reference: Euks at least `core_above_edge` (0.8) above the BL3 trigger edge. A Euk is cut (flag 5) when:
  - its chl:size is below the reference median − `below_core` (cut no higher than `cut_max`) and GL2:GL3 is below `max_GL2GL3`; or
  - its BL3 is more than `ridge_k` robust SDs below the reference's BL3-vs-size line; or
  - it is within `pe_edge_win` of the chl edge with PE:chl `pe_above_core` above the reference's.

  In live files the cut applies only where low chl:size no-PE particles pile up at the chl trigger (`pile_gate`), and only below the first valley above that pile. Preserved runs have no pile gate.
- **Tables:** Euk columns (class 1 only).
- **Large cells** (`large_euk`, live only; user calls 16–17 Dec 2026). The Euk chl tests above are set by the many small Euks. Chl of large Euks levels off with size, and BL3-H saturates (Pro-setting runs; AR104 regular runs at BL3 410 V from ~6 µm). So cells above ~15 µm failed the Euk chl:size cut, the Euk-with-Syn test against the straight chl–size line, or the PE-in-pool rule, and were left unassigned (AR95 Euk runs: as many as were assigned; Pro runs and AR104: most of them). After the final rule check, an unassigned event joins the Euk group when it meets all of these:
  - pigmented, not a time burst, late start, start transient or trigger pile;
  - larger than the file's large Euks: the `ref_prc` (90th) percentile size of the Euks without PE, and at least `min_size` (1.4: ~10 µm from Aug 2019, ~14 µm before);
  - chl no more than `chl_below` (0.4 log10) below the median chl of those large Euks, and chl:size above the detritus cut;
  - no Syn-like PE:chl, except events more than `synpe_size_above_syn` (2.5) above Syn size with PE:chl at least `synpe_PEchl_below_syn` (0.2) below Syn and no crypto spectrum: large cells carrying many Syn, class 5 (not Syn clumps).

  Chl is the merged chl (see Features). Saturated events without GL4 chl (BL3 and GL4 both saturated, PE cells) pass (`sat_ok`).

  Class: 4 where the PE-euk test found PE with a crypto spectrum; 5 where it found PE without one and PE:chl is more than `pe_above` (1.0) above the large Euks'; otherwise 1.

  Held-out live files (255; old classes as reference): Euk group 15–20 µm 0.42 → ~0.88 (Euk runs) and 0.18 → ~0.76 (Pro runs); 20–30 µm 0.38 → ~0.77 and 0 → ~0.6; nothing changes below 10 µm. 97% of rescued old-class Euks kept at `chl_below` 0.4 (0.7 also took a low-chl cluster at 9–13 µm in AR43). IFCB-matched stretches with alternating run types (AR95, AR92, AE2426, HRS2609): Pro and Euk runs now agree above 15 µm.

### 2 Syn

- **Routes:** Syn components; the catch-all; green-loss Syn (step 27: blue-only Syn in a green-laser signal-loss file, after the final rule check, judged on the blue-laser features only).
- **Rules (Syn check):**
  - Pigment present.
  - Inside the Syn window centred on the file's Syn:
    - PE:chl within `syn_PEchl_tol` (0.7);
    - size within `syn_size_tol` above and `syn_size_tol_below` below, widened to the Syn spread;
    - GL2:GL3 inside the Syn components' range ± `syn_GL2GL3_tol` where GL3 is usable.
  - GL2 at or above the Syn PE floor. The floor sits `syn_PE_tol_below` below the Syn cluster, or at a PE gap below it.
  - Not detritus: chl:size above the detritus cut, or above the cut relative to the Syn cluster.
    - The relative cut is the Syn median minus 4 robust SDs in chl:size. Where at least `syn_ref_min_n` (20) Syn reference events remain, it is taken from them, not from every event the mixture labelled Syn (`syn_rel_from_ref`). In rare-Syn files the Syn label can hold mostly low-chl particles, which put the cut far below the real Syn. EN644 (1) C17N04 pro: 52 hand Syn, false Syn 90 → 4. Held-out preserved runs: 699 false Syn removed for 399 hand Syn; live held-out runs: 14 of 300 change, each by under 2%. The Syn PE floor stays on all Syn: from the reference it lost dim Syn below the chl edge (EN668 (1) C001N15 CHL: 1,139 hand Syn).
  - Not both larger than the Syn-on-particle size cut and below the Syn chl-size trend. Catch-all Syn must also be no larger than that size cut.
- **Syn reference:** from checked Syn no larger than `syn_ref_max_size`. It is taken again after the PE-euk, Syn-on-particle and large-Syn moves, for the catch-all and the final check. With no Syn, the `syn_*_default` values are used.
- **Type:** A–D (below).
- **Tables:** Syn columns. The live Syn total = class 2 + flag 7. Green-loss Syn are in class 2 (`class_meta.greenloss_frac_syn` gives their share; their PE and type are unknown).
- **Preserved, Syn reference on a large component (`split.refit_min_chlSSC`, all preserved phyto runs):** when v2's Syn reference is larger than `syn_comp_cap_size` (0), low-chl detritus has dominated the PE fit and the Syn component has landed on a crypto-type cluster. The wrapper reruns v2 with events at chl:size of `refit_min_chlSSC` (0.2) or less left out of the mixture fit (every event is still labelled) and keeps the rerun only if its Syn reference is at Syn size. EN608 01Feb2018(2) C030N09 CHL: hand Syn 0 → 71 of 74, Euk 123 → 1,163 of 1,168. It fires in 2 of 3,490 hand-labelled preserved runs; screening the fit in every run added false Syn (held-out runs +27,751).
- **Preserved, Syn below the PE cut (`split.syn_claim_cut_*`, not Pro runs):** the PE cut (Euk PE:chl mode + `euk_af_above_mode`) can slice the dim-PE bottom of the Syn cloud; those Syn fall to the no-PE pool and become Euk. When the cut is less than `syn_claim_cut_near` (0.4) below the Syn median PE:chl, events up to `syn_claim_cut_band` (0.3) below the cut within `syn_claim_cut_k` (2.5) robust SDs of the Syn size and chl join Syn, except within `syn_claim_cut_gl2_above` (0.15) of the GL2 trigger, where the Syn line meets the particle pile. AR92 (2) C21N19 PE: hand Syn as Euk 40 → 1. Test bed (399 runs): fires in 8; Syn gain 191 hand Syn, 107 hand-none, 1 hand Euk; none lost.
- **Preserved PE runs:** the wrapper unassigns a faint group at the PE trigger below the Syn (`pe_syn_trim`) and catch-all Syn with chl:size below `pe_catchall_syn_min_chlSSC`.
  - **Catch-all junk group** (`pe_catchall_group`, step 25): three groups are fitted to the catch-all Syn plus up to 4,000 main-rule Syn in [BL3 minus the Syn chl-size trend, GL2:GL3], both relative to the main-rule Syn. The lowest-chl group's catch-all events are unassigned when its centre is at least 0.6 below in chl and 0.12 above in GL2:GL3, at least 80% of it is catch-all, and at least 40% has chl area/height below the main-rule Syn 5th percentile (the top of the low-chl particle cloud). A group between it and the main Syn goes too if it is at most 0.3 below, 0.15 above in GL2:GL3, 80% catch-all and 40% poor shape. Main-rule Syn stay. Dim real Syn below the main-rule Syn keep a Syn-like spectrum and pulse shape and are not cut.

### 3 Low-PE crypto and 4 high-PE crypto

Called dim and bright crypto (`Crypto_dim`, `Crypto_bright`) before 2 Dec 2026. Class 3 also takes every red-shifted crypto (spectrum step 1 below) whatever its PE; in the runs checked the red-shifted group is also the low-PE one.

- **PE-euk test:**
  - Pigment present and PE detected: GL2 above the large Euks' PE:chl-vs-chl spillover trend + `peeuk_spill_sd` (3) robust SDs, capped at the residual valley. With fewer than `peeuk_spill_min_n` large Euks, `peeuk_min_GL2` is used instead.
  - Larger than Syn + `peeuk_size_above_syn` (0.6).
  - chl:size above the detritus cut.
  - Either PE:chl more than `peeuk_PEchl_below_syn` below Syn, or a crypto-type spectrum (BL2:GL3 below Syn by more than the larger of `peeuk4_dBL2GL3` and `crypto_dB_sd` robust SDs of the Syn spectrum). The spectrum route also needs PE:chl below the Syn median, unless GL2 saturates or PE is more than `crypto_min_PE_above_syn` above Syn.
  - Where chl saturates, only a crypto-type spectrum shows PE.
- **Crypto vs Euk with Syn:**
  - Crypto-type means below every Syn type in the file (the low end of the Syn spectrum less a margin).
  - Events with far more PE than a Syn keep the median-relative cut.
  - GL2-saturated events are crypto-type unless a usable BL2:GL3 says otherwise.
  - Events on the file's crypto spectrum join the crypto group (`crypto_join_*`).
  - **Cluster straddling the cut (`crypto_join_cut`, live and preserved):** a tight cluster with BL2:GL3 from 0.15 below to 0.1 above the median-relative cut and PE above about 3 Syn is taken whole when it has at least `crypto_min_group_n` events, robust SDs of 0.06 or less on both spectra and GL2:GL3 more than 0.15 below Syn's. Events within 3 robust SDs on both spectra join it and stay out of the low-PE/high-PE fit. Live EN608 (Feb 2018): one crypto cloud sat on the cut, and the half above it became Euk with Syn and Syn clumps. Held-out runs barely change (15 live events, 6 preserved).
  - Events crypto-type on both spectra are crypto (`crypto_both_spectra`, live and preserved): BL2:GL3 below the median-relative cut and GL2:GL3 below every Syn type. Where the Syn spectrum has a long low tail, the BL2:GL3 low end falls below the file's own cryptos (AR92 preserved C25N02).
  - The high-PE route (more than `crypto_min_PE_above_syn` above Syn, BL2:GL3 below the median-relative cut) also needs GL2:GL3 no more than `crypto_loose_max_dG` (0.1) above the Syn median where GL3 is usable and GL2 unsaturated. With two Syn pigment types the median-relative cut falls between them, and Euks holding many type-2 Syns' PE passed it (AR92 preserved(2) C21N19).
  - **PE floor:** unsaturated crypto-type events with PE below the file's 1st-percentile Syn PE (`crypto_min_PE_syn_prc`) are not crypto; they go on to the Euk and catch-all rules. A crypto holds at least one Syn's PE. The floor applies only where the PE density dips between the below-floor events and the rest of the unsaturated crypto group (`crypto_floor_gap_max`, 0.5, the `pe_gap_ratio` test); a continuous cloud keeps its dim tail (preserved EN627 C03N03, AR99 C02N16).
- **Low-PE/high-PE split (one method, live and preserved), with at least `min_ref_n` Syn:**
  1. **Spectrum:** BL2:GL3 against the Syn in the fixed window `crypto_syn_ref_window` (BL2−GL2 −0.40 to −0.10). Red-shifted (below `crypto_red_dB_ref`, −0.70) = 3. With too few window Syn, the all-Syn reference and `crypto_red_dB` are used.
     - **File's own red valley (`crypto_red_valley`, live and preserved):** the cut moves to a dip in the file's BL2:GL3 density (unsaturated, usable crypto-type events; bandwidth 0.03) between −0.80 and −0.50 when the dip is no more than 0.3 of the lower side peak and has at least 10 events on each side. Some cruises' red group sits near −0.71 (EN617, TN368 2019), so the fixed −0.70 cut split it.
     - With no dip (no minimum below 0.6 of its side peak), a compact group (robust SD ≤ 0.1) whose median lies within 0.1 of the cut goes whole to the side of its median: all red (3) or all main-spectrum (on to step 2). Kept in `info.crypto_red_cut` and `crypto_red_valley`.
     - **Far-group guard (`crypto_red_valley.far_guard`, step 31, live and preserved):** that whole-group call is skipped, and the fixed cut kept, when a separate group of at least 10 lies below the window beyond a dip of 0.3 or less (EN720 C07N06: 11 low-PE at −0.95 with the SYBR correction on). On the 300-file live hold-out set it changes nothing; on in live runs too so both use the same rule.
  2. **PE among the main-spectrum events:** a two-group fit in PE, including GL2-saturated events at their BL2-estimated PE. It needs at least `crypto_split_min_n` events in the fit (GL2-saturated ones included) and is accepted when both groups are populated and compact, at least `crypto_min_sep` apart, and with a density gap (`crypto_pe_gap_max`); the lower group = 3. A group smaller than `crypto_min_group_n` passes when the split is clear (`crypto_split_small`: at least 8 events, separation 5 or more, gap ratio 0.2 or less). With GL2-saturated events in the fit, the split is rejected when the lower centre lies within `crypto_split_sat_margin` (0.1 log10) of the saturation PE: unsaturated events pile up just under the GL2 ceiling (AR61B 11Nov2021(7) Sample(39)).
  3. **No PE split:** events just above the red cut follow PE toward the nearer group (`crypto_pe_follow`).
  4. **GL2-saturated:** 4.
  5. **No usable spectrum:** by PE.
  6. **Two-dimensional split (`crypto_2d`, step 30, live and preserved), in [BL2:BL3, PE]** (BL2:BL3 = PE:chl under the blue laser; PE from BL2 where GL2 saturates). Low-PE and high-PE cryptos often lie on a diagonal there, so on PE alone the high-PE group's lower tail overlaps the low-PE group, and on BL2:GL3 the red cut can run through the low-PE group (EN617 preserved C05N06, C01N01).
     - **Fallback,** where no PE split was accepted: a two-group fit to all usable cryptos gives two centres; the cryptos are cut by a straight line across the line joining them, at the density minimum between them, if that dips to `max_gap` (0.5) or less. Not used if either side has fewer than `crypto_min_group_n` events, the low side's median PE is `crypto_min_PE_above_syn` or more above Syn (one high-PE cloud: live AR95 21Oct2025 AltPro(26) Euk(21)), or the low side sits within `crypto_split_sat_margin` of the GL2 ceiling (AR61B 11Nov2021(7) Sample(39)). Assigning by mixture membership instead of a line let a tight group inside a wide one take a band in the middle.
     - **Boundary:** each crypto with a usable BL2 goes to the nearer class-3 or class-4 median in [BL2:BL3, PE] (axes scaled by the two groups' pooled robust SD, equal weights) when it is closer to it than to its own class's median by the factor `boundary_r` (0.5).
     - Kept in `info.crypto_split` (`split2d`, `gap2d`, `reject2d`, `n_boundary`).
  7. **Clear valley keeps the spectral split (`crypto_valley_keep`, live and preserved):** where the red cut sits in a BL2:GL3 dip of 0.3 or less (`crypto_red_valley`), PE-follow, the 2D fallback split and the boundary pass are skipped. The main group's low-PE tail (PE below about 1 Syn, just right of the cut) is high-PE, not low-PE (user call, 15 Dec 2026; live HRS2303 03May2023(2) Sample(43), AR82A). The old live classes call that tail low-PE, so live hold-out agreement with them falls (about 680 events in 300 files); preserved hand-gate agreement falls 7 events in 181 runs. EN617 preserved C05N06 (dip 0.41) and C01N01 (no dip) keep the 2D split. `info.crypto_split.valley_keep`, `valley_gap`.
  8. **Fixed cuts on the bead-calibrated scale (`crypto_abs`, step 32, live only):**
     - **Split while BL2 was 590/40** (run date before 1 Jul 2018: EN608, AR28B, AR29; `split_590_only`): the low/high-PE cut is fixed at BL2:GL3 −0.40 (`split_590`; −0.60 `split` elsewhere if `split_590_only` is off), moved to a dip within ±0.1 (`valley_hw`). It replaces the Syn-relative red cut, and the PE steps (2D fallback, PE-follow, boundary pass) are skipped (`skip_pe_steps`). With that filter both crypto groups sit 0.2–0.3 higher in BL2:GL3, so the −0.70 cut fell left of both. EN608 late 1 Feb: the compact low-PE cluster (BL2:GL3 −0.52, PE 0.4 Syn, PE:chl −0.8) was called high-PE while the same cluster was low-PE in the files on either side; low-PE was 0 in about 220 of 645 files.
     - **Spectral floor** (`on_spec`, all live runs): the crypto-type cut (below Syn) is raised to a fixed BL2:GL3 of −0.25 (−0.12 with BL2 590/40), never closer than 0.1 to the Syn median (`min_below_syn`), so high-PE cryptos above a low Syn-relative cut are not Syn clumps.
     - EN608 every 4th file: low-PE 11,481 → 15,630, high-PE 26,692 → 28,885, Syn clump 12,486 → 8,044, Syn −0.06%. Live hold-out (300 files): 22 change, 13 closer to the old classes, none further. Off in preserved runs (shifted spectra; step 31).
- **With fewer Syn than `min_ref_n`:** 3 below `crypto_min_PE_above_syn` Syn equivalents of PE, else 4.
- **Catch-all cryptos:** need a crypto-type spectrum (`catchall_crypto_spectrum`), then take 3 or 4 by the same rules, not their neighbours' label.
  - **Margin:** catch-all events with crypto neighbours less than `catchall_crypto_margin` (0.1 log10) above the crypto cut in BL2:GL3 count as crypto-type for both the crypto spectrum and the PE-euk test, if they have PE above the large-Euk spillover trend, pigment, size above Syn + `peeuk_size_above_syn` and chl:size above the detritus cut, and are not pile events. If they then meet the crypto rules they are 3 or 4, not Syn clumps (crypto clouds that straddle the cut). They are marked in `rule_ref` so the final check and the preserved wrapper keep them.
- **Preserved:** the wrapper keeps crypto-named component events that v2's event test dropped when their PE:chl is `cryptokeep.PEchl_above_euk` above the Euks: low-PE or high-PE by v2's per-event PE estimate (`rule_ref.pe_est`, from BL2 where GL2 saturates), and high-PE if GL2 saturates. It also takes a compact rejected low-PE group as low-PE crypto (`lowpe_crypto`, was `dimcrypto`).
- **Tables:** own columns `Crypto_lowPE` and `Crypto_highPE`. Scoring pools 3, 4 and 5 as PE euk (the hand gates have only that group).

### 5 Euk with Syn

Possible grazers with ingested Syn, or Syn attached: Syn-like PE spectrum, about one Syn's PE, Euk-level chl.
- **Routes:** PE euks with a non-crypto spectrum; Syn-check rejects with a Syn-like spectrum and PE:chl between the Euks' and Syn − `peeuk_PEchl_below_syn`; the catch-all; large cells (`large_euk`, live; see 1 Euk), including large cells with Syn-type PE far beyond clump size.
- **Rules:**
  - Pigment present.
  - Larger than Syn + `peeuk_size_above_syn`.
  - chl:size above the detritus cut.
  - Within `euksyn_max_chl_below_euk` (0.5) of the Euk chl-size line. Below that line → unassigned, flag 1 (`euksyn_low_chl_class` = 0).
- **PE floor:** GL2 at least the `euksyn_min_syn_PE_prc` (1st) percentile of the file's Syn GL2, kept within `euksyn_min_core_sd` robust SDs of the main Syn cluster; below it → Euk (1). It applies after every route and needs `min_ref_n` Syn.
- **PE detected (preserved runs only, `euksyn_need_pe`):** `has_pe`, PE:chl above the run's Euk autofluorescence; else → Euk (1). Bright Euks whose chl spillover just clears the PE-euk spill floor entered class 5 without it. Live files skip this: there `has_pe` is a fixed PE:chl cut that bright Euks carrying one Syn's PE fail.
- **Syn clumps:** class 5 with PE more than `euksyn_max_PE_above_syn` (0.6, about 4 Syn) above the main Syn cluster's GL2 mode (BL2-estimated where GL2 saturates), PE:chl from that PE within `euksyn_clump_PEchl_tol` (0.3) of the Syn's, and meeting the class-11 rules → Syn clump (11). Others with that much PE stay class 5.
- **Catch-all class 5:** chl no lower than the main-rule Euks.
- **Type:** the Syn type of the carried Syn.
- **Tables:** own column `Euk_with_Syn`; in neither the Euk nor the Syn totals.

### 6 Euk, PE raised by preservation

Euks whose PE-channel signal is raised by preservation. The live sample nearest in time has the same Euks with GL2 1.5–2.3 log10 lower.
- **Route:** class-5 events that form one compact population (`peeuk_cluster`):
  - tight PE:chl and GL2:GL3 (robust SD);
  - PE in proportion to chl near the centre;
  - GL2:GL3 clearly above the file's Syn.

  Preserved runs (`peeuk_cluster.seed_catchall`): when no cluster formed from class 5, the same test is applied to catch-all Euks with GL2:GL3 at least `min_dGL2GL3_syn` above the file's Syn; accepted members are class 6 (EN608 C030N05 PE).

  Catch-all events join only inside that cluster's window. In preserved runs the wrapper also sets class 6 where a rejected group's PE spectrum is not crypto-type.
- **Event by event (preserved runs only, `euksyn_pe_shift`):** after the Euk-with-Syn post-steps, class 5 with GL2:GL3 above the run's Syn 99th percentile and at least `euksyn_pe_shift_min_dG` (0.15) above the Syn median, GL2 unsaturated, and meeting the class-6 rules. Where GL3 is near its floor the ratio uses GL3 raised to the usable level (a lower bound). Live class 5 sits inside the Syn spectral range, so live files skip this.
- **Rules:** pigment present; PE detected; chl:size above the detritus cut; no smaller than Syn − `euk_min_size_below_syn`.
- **Tables:** own column `Euk_PE_shift`, not in Euk (Euk total = Euk + Euk_PE_shift). Scoring counts it as Euk.

### 7 Pro

- **Routes:** Pro components only (the catch-all adds none). In files run without Pro settings: unassigned Pro-like events (`pro_in_euk_runs`). Preserved: the wrapper's Pro steps.
- **Component tests (Pro-setting files)**, against the file's Syn components:
  - Smaller than Syn by more than `pro_min_size_below_syn`, but by no more than `pro_max_size_below_syn`, and no larger than `pro_max_size_abs`.
  - chl:size below Syn, within a limit that grows with height above the chl trigger (`pro_max_chlSSC_below_syn` to `_far`).
  - Compact in size (`pro_max_sd_size`). Where a component sits within `pro_sd_trunc_win` (0.4) of the SSC edge, its size spread is also taken from the events above its mode, and the larger is used (`pro_sd_one_sided`, size only).
  - A bottom slice, or a Syn-sized part, next to an accepted Pro component is kept as Pro.
  - With no Syn component, the fixed `pro_max_SSC` applies.
- **Event rules:**
  - Pigment present or chl at the trigger edge.
  - No PE: GL2 at or below the file's Pro ceiling (from its Euks), or PE not detected.
  - chl pulse not wide (`pro_max_AH_above_ref`).
  - Not detritus: Pro's own cut `detritus_max_chlSSC_pro`, and relative to the Pro cluster.
- **Files without Pro settings:** the chl trigger cuts the Pro cluster.
  - Candidates are unassigned events with no PE, at or above the chl edge, sized Syn − `pro_eukrun_size_below` to Syn + `pro_eukrun_size_above`, and with chl:size up to `pro_eukrun_max_chlSSC`.
  - As a population they are Pro unless they are the trigger-noise pile (flag 3): short chl pulses, or chl collapsed on the edge (chl SD below `pile_max_sd_chl`, more than `pile_min_frac_edge` within 0.1 of it, no size–chl relation). They must also be compact in chl (robust SD up to `pro_eukrun_max_sd_chl`, 0.15): a broad spread is scattered background, not a cluster, and stays as it was. `info.pro_lower_bound` is set; the remaining Pro-like events carry flag 4.
  - Where a mixture component's events are now mostly Pro, its Euks within the same limits become Pro too, after the per-file Euk chl:size cut (so the Euks it cuts stay cut): the Pro-like rule (smaller than the Syn peak, BL3 below `pro_max_BL3`) otherwise cuts a bright Pro cluster in two.
- **Preserved:**
  - Pro in CHL runs too (`pro_in_chl_runs`), with `info.pro.lower_bound` where the trigger cuts the cluster.
  - Large, bright Pro: deep samples, larger than Syn (`large_pro`: a group fit on small no-PE Euks in [chl:size, GL2:GL3], with an LDA fallback).
    - Since discrete 2026-12-19e the group fit needs separation `lp_min_sep` 2.3 (was 2.5), GL2:GL3 offset `lp_min_d_GL2GL3` 0.15 (was 0.2) and at least `lp_min_gmm_n` 100 Pro events (was 50; the LDA fallback keeps `lp_min_group_n` 50). AR92 C12N02 CHL (375 hand Pro) sat on both old edges: dG 0.187–0.24 and separation 2.49–2.78 by random start and chl fill, so its Pro came and went. Over 20 random starts in the held-out CHL and pro runs, false low groups reach separation 2.11 (EN617 C13N18), or are thin GL2:GL3 tails of 45–97 events under the Syn/Euk cloud that score high separation (HB1907 C01N05 2.46, AR61B C05N06 2.84; no hand Pro). Real large-Pro groups have 185–2,320 events. C12N02 now passes at every start. Held-out (tuning, 2a, 2a′, 2b; CHL and pro): 7 runs change, all toward the hand gates. C12N02 0 → 260 Pro (215 hand Pro), agreement 0.75 → 0.84; six runs lose 45–88 false Pro.
    - Since discrete 2026-12-20a the LDA fallback's dominant route (at least `lp_lda_dominant` 75% of candidates on the Pro side, median score 1.2) needs only `lp_lda_min_n_dominant` 30 Pro-side events (was `lp_min_group_n` 50). EN688 C10N17 pro: 44 events, 79% on the Pro side, median 1.38, no Pro; the paired CHL run's group fit takes 166 (118 hand Pro). No held-out run changes.
  - Dominant Pro basin with a trigger strip (`nope.pro_trigger_band` 0.2, since discrete 2026-12-20b, live since v2 2026-12-20b): a no-PE basin holding most of the pool (`pro_sd_dominant_frac`) that fails the chl-spread test (`nope.pro_max_sd_chl` 0.3) is measured again without its events within 0.2 log of the BL3 trigger. If it then passes it is Pro, and its Pro events in that band (basin core, tail and below-pool) are unassigned. EN688 (1) pro_hi C07N23: one basin of 23,726 events, chl SD 0.331 with the trigger strip of dim Pro and particles (hand-unassigned); Pro 308 → 16,245 (14,205 of 14,318 hand Pro, 1,968 hand-unassigned added). Widening the limit to 0.36 instead found the same hand Pro but added 7,500–9,700 hand-unassigned per run. Over all 27 EN688 pro_hi runs only C05N23, C05N24 and C07N23 change. Held-out (CHL and pro): only EN688 (1) pro_hi C05N23 changes, 0.691 → 0.857.
  - Trigger pile under a Pro peak (`nope.pro_strip_ratio` 1.5 with `nope.pro_strip_sd` 0.3, since discrete 2026-12-20d, live since v2 2026-12-20b): where the largest Pro basin peaks at least the trigger band (0.2) above the BL3 trigger, the band's mean count per 0.05 bin in the basin's catchment, over the peak's (3-bin mean), is divided by what a Gaussian Pro cluster of chl SD 0.3 (the Pro chl-spread limit) puts in the band. Above 1.5 (and at least 50 events) the band is a pile on the trigger and its Pro become unassigned. A peak inside the band is a trigger-cut cluster and is not tested. Discrete 2026-12-20c compared the band with the band mirrored through the peak (ratio 2); Pro BL3 distributions are skewed low, so that cut smooth Pro tails (EN720 pro C19N15: mirror 5.0, Gaussian 0.85, 1,980 hand Pro removed; HB1907 pro_hi C19N08). Values: EN688 pro_hi C07N21 4.8, C02N24 2.3, C02N22 2.0, C08N24 2.0, C08N22 1.7 (a second hump on the trigger), TN368 C38N24 1.8 and C100N24 1.6 cut; EN688 C10N23 1.43 (broad tail), HB1907 C19N08 1.1, EN644 C12N18 and AR92 C12N18 1.08 (hand gates stop above a modest excess) not cut. Hand gates disagree between runs on this strip, most of all those not gated by the NES-LTER gater. Against the mirror test: hold-out tuning 0.8847 -> 0.8850, 2a 0.8662 -> 0.8651, 2a' 0.9118 -> 0.9130, 2b same; EN688 pro_hi 27 runs 0.791 -> 0.796; at 2 the TN368 runs lose about 0.13 each. Live (v2 2026-12-20b): AR95 19-21 Oct Pro-settings files carry a steady pile of about 90-280 events on the trigger, cut in 55 of 197 sampled files with Pro (AR95 19Oct2025 AltPro(9) Pro(13) ratio 4.5); live hold-out T/L1/L2: 4 of 300 files change (AR95 Pro(13), Pro(16), AR78 Sample(36), AR82A Pro(1)), medians and pass counts unchanged.
  - Below-pool Pro rescue only at chl:size >= `nope.below_pool_min_chlSSC` 0 (since discrete 2026-12-20c): EN688 pro_hi C01N24 and C01N23 had a 1,100-4,800 event wedge at chl:size -0.15 beside a trigger-cut Pro cluster, nearly none hand Pro (C01N24 0.74 -> 0.85).
  - Floor-pile and wide-pulse cuts. Since discrete 2026-12-20c the floor-pile valley (`pro_floor`) is found on Pro plus the unassigned no-PE pool events within Pro's 5-95% size range (`pro_floor.pool`), not on Pro alone, so it does not depend on which floor events earlier Pro rules took (EN688 pro_hi C01N21: without the below-pool events the valley vanished and a 9,800-event pile became Pro).
  - `info.pro.uncertain` where many Pro-like events are low in chl.

### 8 Syn on particle

About one Syn's pigment on a much larger particle: an aggregate, detritus, or a grazer.
- **Rules:**
  - Syn spectrum and Syn PE:chl (`synpart_PEchl_tol`, `synpart_GL2GL3_tol`).
  - About one Syn's chl (`synpart_BL3_below`/`_above`), above the chl trigger edge.
  - Larger than the core Syn by `synpart_min_size_above` and `synpart_size_sd` SDs.
  - Below the Syn chl-size trend by `synpart_below_trend`. With fewer than `min_ref_n` (50) core Syn the trend is the line through the Syn centre (core size, Syn chl) at `syn_trend_fallback_slope` 0.65, the median fitted slope over 407 preserved hold-out runs (since v2 and discrete 2026-12-20a/b). Before, this fallback was a flat line about 1.2 log above the Syn chl, so every event was below it. About 5% of preserved hold-out runs use it, and one live hold-out file. Held-out: live unchanged; preserved 6 runs, 5 lose 1–2 doubtful class 8 (EN627 (2) C26N03 0.555 → 0.571), EN720 (1) C11N02 CHL (19 hand Syn) keeps 12 class 8 that the few-Syn cap had cleared, 0.688 → 0.489.
  - No upper size limit; exempt from the chl:size detritus cut.
  - None in runs without a chl trigger edge (preserved PE runs), where one Syn's chl cannot be shown to be measured.

  Events larger than Syn and below the trend that fail these are unassigned, except:
- **Few-Syn cap** (preserved, `synpart_cap`, since discrete 2026-12-20a): class 8 is judged against the file's own Syn, so with few Syn the upper-PE edge of a large particle cloud passes (EN688 (1) C03N01 CHL, deep: 536 class 8, 22 Syn, all hand none). Where a run has fewer than `synpart_cap.min_syn` (20) Syn, or more than `synpart_cap.max_ratio` (2) times as many class 8 as Syn, all its class 8 are unassigned. Held-out class 8 per Syn: median 0.03, 99th percentile 1.7. Held-out (CHL and pro): 4 runs change, all toward the hand gates (EN695 C03N06 CHL 0.38 → 0.81, EN720 (1) C11N02 CHL 0.50 → 0.69, EN727 (2) pro C09N01 0.52 → 0.65, EN727 (2) C06N01 CHL 0.14 → 0.30).
- **Syn bottom claimed to Pro in CHL runs** (preserved CHL runs, `claim_keep_syn`, since discrete 2026-12-21b): in split mode v2 gives Pro the claimed Syn near a Pro basin that are spectrally nearer it (`split.claim_pro_spec`, the PE:chl midpoint between the basin and the Syn). In CHL runs the "basin" can be the Syn's own bottom on the chl trigger, where chl stops falling but GL2 keeps falling, and the midpoint then lies inside the Syn cluster (EN688 (3) C07N17 CHL: 531 hand Syn to Pro, GL2:GL3 0.20 vs Syn 0.35). Where the claim fired, v2 is rerun without it; claimed events that it then keeps as Syn become Syn, and the rest stay Pro. With the claim simply off, 5,952 Pro in about 50 CHL runs fell to unassigned, 4,799 of them hand Pro (EN720 (2) C07N06). The claim covers only events in v2's Syn PE component, so a trigger pile without Syn-like PE cannot become Syn this way. 918 CHL runs on 12 cruises: 1,235 events to Syn in 5 runs (EN688 C07N17 +369, C01N24 +218, EN687 C07N15 +72, EN688 C05N22 +12, and EN668 C002N17_settings_BL3_hv +564, a voltage-test file with no hand labels); 444 hand Syn and no hand Pro among them. User mark EN688 C07N17, 21 Dec 2026.
- **Syn cluster bottom below the PE:chl cut** (preserved, `syn_bottom`, since discrete 2026-12-21a): has_pe's PE:chl cut comes from the Euk autofluorescence mode (`euk_af_cut`); where that mode is off (few Euks, a Pro peak) the cut can sit at or above the Syn's own PE:chl mode, and the lower half of the Syn cluster goes to the no-PE pool, where a Pro basin, the split-mode Pro claim or the Euk rules take it (EN688 (1) C01N24 CHL, pro, pro_hi and PE; EN706 C09N19 pro run a day later: cut −0.15, Syn mode −0.23, while the same sample's CHL and PE runs put it at −0.71). Where the cut is within `trigger_below` (0.1) of the Syn mode or above it, Pro, Euk and unassigned events below the cut become Syn if their PE:chl is at or above the Syn's mirrored lower edge (mode − (97.5th percentile − mode)), their size is within the Syn's (median − `size_lo` 0.5 × (97.5th percentile − median) up to the 97.5th percentile) and their GL2:GL3 is at or above the Syn's 10th percentile. Needs `min_syn` (100) Syn. Moving the cut down and refitting instead was tested and dropped: in the same runs it also moved a larger upper-PE Euk group (size −1 to +0.5, GL2:GL3 about 0.55) to Syn or unassigned (EN687 C13N19 PE, EN688 C01N24 PE_hi) and shifted 1,555 Syn elsewhere. 12 cruises, 1,655 phyto runs: fires in 18 (EN688, EN687, EN706, EN644); 2,439 events to Syn (1,353 from Pro, 375 from Euk, 711 unassigned), 229 hand Syn and 265 hand Pro among them (the hand Pro all in EN688 pro and pro_hi runs, whose hand Pro gates reach into the Syn). User marks EN688 C01N24 and pick of the after-the-fact version over the refit, 21 Dec 2026.
- **Syn's BL2:GL2 for Syn-bearing events** (preserved, `synpart_b2g`, since discrete 2026-12-20e): a Syn on a particle, in a clump or with a Euk can add chl, scatter and size but not change the Syn's PE excitation ratio, so it keeps the Syn's BL2:GL2. The class 5/8/11 rules check PE only through GL2, so large low-chl particles whose BL2 is their own signal passed (EN668 (1) C001N01 CHL: 327 class 8 at BL2−GL2 about 0.6 above the Syn, SSC about −0.1, chl:size 0.34, no hand Syn; a diagonal streak in the review's Syn-type panel). Classes 5, 8 and 11 with BL2−GL2 above the run's Syn limit, its Syn 99th percentile (at least `min_above` 0.2 above the Syn median, so runs with two Syn types keep both) plus `margin` (0.1), are unassigned. Events within `sat_tol` (0.05) of the run's GL2 ceiling are exempt, since GL2 saturation inflates BL2−GL2 (EN644 C07N07). Needs `min_syn` (20) Syn. 12 cruises, 1,674 phyto runs: 663 / 15,406 / 63 class 5 / 8 / 11 removed (5.5% of class 8), 17 hand Syn among them in 14 runs; biggest cuts EN617 (2) C35N08 and C35N04 (about 1,400–1,500 each), EN668 (1) C001N15 (675). Class 2 is not touched. User pick of margin 0.1 over 0.2, 20 Dec 2026.
- **Wider route** (`synpart_wide`, step 22): an event still unassigned after the catch-all is Syn on particle if its chl:size is below `detritus_max_chlSSC`, its PE:chl is within `synpart_wide.PEchl_tol` (0.5) of Syn's, its spectrum matches Syn's, its chl is from `synpart_BL3_below` under to `synpart_wide.BL3_above` (1.0) over the file's Syn and above the chl trigger edge, it is larger than the Syn on particle size cut, and it is `synpart_wide.below_trend` (0.15) below the Syn chl-size trend. It takes only unassigned events, so no other class changes.
- **Type:** the Syn type.
- **Tables:** count only (`SynPart_count` in the live AttuneTable); not in Syn abundance, size or carbon; not in the EDI tables.

### 9 Bacteria (SYBR runs)

`assign_class_hbac`: stained (BL1 − SSC above `hbac.stain_min`), above the BL1 trigger edge, no larger than `hbac.bact_max_SSC`, and not phytoplankton by chl or PE excess over the SYBR spillover lines.
- **Floor above the BL1 trigger** (`hbac.bact_floor`): BL1 at least `bact_floor.base` (0.15) above the trigger edge, plus `bact_floor.slope` (0.25) per log SSC below `bact_floor.knee` (−2.3). Below it (trigger-floor noise pile, reaching higher at small SSC) events are unassigned. 10 whole cruises, 753 runs: auto/hand bacteria within 5% 453 → 722 runs, median 1.039 → 1.004.
- **Type:** HNA/LNA (`bact_type`), cut at the run's SYBR density valley, or fixed where there is none.
- **Also in SYBR runs:** Syn (2), Euk (1) and Pro (7) by chl and PE excess. PE euks are left unassigned, so SYBR Euk is not comparable with phyto Euk (decision 29 Nov 2026).
- **Low-chl unstained Euks in SYBR runs** (`hbac.euk_lowchl`): after the large-Pro step, Euks with chl:size below `euk_lowchl.max_chlSSC` (1.0) and stain (BL1 − SSC) below `euk_lowchl.max_stain` (0) are unassigned: a particle band under the Euks (EN661) and unstained junk (EN688 C04N15). 596 runs with ≥ 50 hand Euk: within 20% 348 → 375, above 1.5× 79 → 43; 1.4% of hand Euk lost.
  - Since hbac 2026-12-19d `max_chlSSC` is 1.2 (was 1.0): EN688 C10N09 (199 m) had 166 auto Euks against about 7 from its CHL run, the unstained upper edge of the particle cloud at chl:size 1.08, most let in by the stained-Euk rule. Against CHL-run Euk counts (11 cruises, 690 runs, on top of the relaxed large-Pro rule): within 30% 374 → 380, over 1.5× 56 → 24, under 0.5× 38 → 47; 0.9% of hand Euks lost; C10N09 166 → 16. EN661's median falls 0.95 → 0.76: in C02N01, C05N04, C12N06 the dropped events are a thin unstained streak under the Euk cluster (stain −0.65 to −0.70, chl:size 1.07, 1 hand Euk per run; user call 19 Dec 2026: cut). Requiring stain > 0 in the stained-Euk rule instead was weaker (over 1.5× 37, C10N09 38).
- **Pro-edge Euks from the stained-Euk rule** (`hbac.euk_stained_pro`, hbac 2026-12-19e): after the large-Pro step, Euks added by the stained-Euk rule with BL3 below `max_BL3` (0.4) and chl:size below `max_chlSSC` (1.15) are unassigned. Just past the bacteria size cap the rule took the large end of the stained bacteria/Pro cloud (EN688 C11N24, C04N20, AR39B C11N09: SSC about −1.1, BL3 about 0, chl:size 1.06–1.12, continuing the Pro column, no hand Euks) where the large-Pro rule stays off. CHL-run Euk counts, 690 runs: over 1.5× 24 → 22, under 0.5× 47 → 50 (runs whose SYBR Euks are low for other reasons), 0.09% of hand Euks; C11N24 165 → 142, C04N20 555 → 427. At chl:size 1.3 it took the low edge of real small-Euk clusters in summer EN687 (C13N19, C13N16 at 1.23–1.26; 0.4% of hand Euks). Left unassigned rather than Pro (user call 19 Dec 2026).
- **Small stained picoeuks below the size cap** (`hbac.picoeuk`, hbac 2026-12-20a): after the Pro steps, unassigned or bacteria events with SSC between -1.6 and `bact_max_SSC` (-1.2), chl over the SYBR line above 0.25, chl:size above 1.4, stain (BL1 - SSC) above 0.7, PE:chl at least 0.3 below the bacteria's and BL1 above -1.7 become Euk. Hand Euks there (summer EN687 C13N16 / C13N19, EN655 C07N13) sat under both the chl-excess cut and the size cap and were counted as bacteria. Against CHL-run Euks, 690 runs on 11 cruises: within 30% 377 -> 408, under 0.5x 50 -> 40, over 1.5x 22 -> 22; 53 runs move >10% closer, 1 farther (EN687 C09N05, already over, gains only hand Euks); 90% of the added events are hand Euks. Real code: EN687 C13N16 951 -> 1,488 Euks, C13N19 421 -> 586 (CHL runs 2,692 and 1,168: summer small Euks below SSC -1.6 still overlap the bacteria). A first version without the stain limit took bright large Pro (stain ~0.45; AR38 C12N15, EN644 C17N07, all hand Pro); the stain limit and acting after the Pro steps keep Pro out. The added events come out of bacteria, so heterotrophic bacteria drop too.
- **Large Pro in SYBR runs** (`hbac.lp`): Pro-like "Euks" (BL3 below `lp.max_BL3`, chl:size below `lp.max_chlSSC`, PE:chl at least `lp.min_below_sybr` below the bacteria's) become Pro where they dominate: at least `lp.min_n` of them; their stained ones (BL1 − SSC above `lp.min_stain`) at least `lp.min_ratio` times the run's other Euks and at least `lp.min_frac_stained` of all of them. Unstained particle bands stay Euk. Once on, only the stained candidates (BL1 − SSC above `lp.min_stain`) become Pro; unstained ones are unassigned (`lp.stained_only`).
  - Since hbac 2026-12-19c `lp.min_n` is 50 (was 200) and `lp.min_ratio` 1.0 (was 1.5). Scored against the CHL-run Euk and Pro-run counts on 11 cruises (690 SYBR runs), the rule turns on in 17 more runs: deep runs at 2–7× their CHL-run Euks come to about 1×, and the Pro they gain match their Pro runs (AR38 C10N03 152 vs 162 events, EN644 C08N03 131 vs 139, AR92 C08N03 98 vs 129); EN688 C12N17 94 → 39 Euks against 43. Runs within 30% of the CHL count 362 → 374, over 1.5× 68 → 56; 0.2% of hand Euks moved, mostly EN644 C09N08 (1.32× → 0.62×) and EN688 C01N21 (1.34× → 0.64×), where small Euks sit among the large Pro. EN688 C12N18 stays off (53 stained candidates against 82 other Euks). A blanket guard (every Pro-like Euk to Pro) was rejected: it moved 12,658 events to Pro in runs whose Pro run has under 2,000 Pro/mL and put 21 more runs under half their CHL count.
- **Pro in SYBR runs, trigger floor:** Pro need BL1 at least `hbac.pro_min_above_bl1_edge` (0.3) above the BL1 trigger edge. Events on the floor have an inflated BL3 − BL1 (EN727 C11N14).
- **Pro in SYBR runs, streaks under the cut** (`hbac.pro_streak`): the bacteria core's median and robust SD of BL3 − BL1 are fitted as lines against BL1. Bacteria that are Pro-coloured, stained, Pro-sized (SSC at most `pro_max_SSC`), off the BL1 floor, with chl:size below `lp.max_chlSSC` and more than `pro_streak.min_z` (2.5) SDs above the line become Pro where they bunch in BL1: in 0.05 bins where they are at least `pro_streak.min_frac` of the core and `pro_streak.min_bg` times the run's median fraction, at least `pro_streak.min_n` in all. SYBR Pro counts are lower bounds where most Pro sit inside the bacteria cloud (AR39B C06N20: 10,200 per mL against 66,800 in its Pro run).
- **Pro in SYBR runs, below the chl-excess cut** (`hbac.pro_ext`): in runs with at least `pro_ext.min_pro` Pro, stained bacteria with BL3 − BL1 at least `pro_ext.min_above_core` (0.25) above the core but under the cut, Pro-coloured (PE:chl at least `pro_below_sybr` below the bacteria's), BL3 below the run's Pro median and chl:size below `lp.max_chlSSC`, become Pro if at least `pro_ext.min_frac` of their `pro_ext.k` nearest Pro/bacteria in [BL1, BL3, SSC] are Pro.
- **Syn in SYBR runs, junk under a GL2 valley** (`hbac.syn_valley`): among the run's Syn, the deepest valley in GL2 (KDE). If it is clear (dip below `max_dip`), with at least `min_low` Syn below and at least `min_high` and `min_high_frac` of that number above, and the lower group has junk-like median chl:size (below `max_low_chlSSC`, 1.1) and stain (below `max_low_stain`, 0.3), the Syn below are unassigned. A particle streak just above the bacteria (AR38 C04N08: 1,023 auto vs 89 hand) otherwise passes every Syn rule. 10 cruises: Syn runs above 1.5× hand 58 → 33.
- **Syn in SYBR runs, groups on the bacteria's PE tail** (`hbac.syn_tail`, hbac 2026-12-19a): per fitted Syn group (GMM component; all of a run's Syn where there was no fit), if the median PE over the SYBR line (pex − op) is below `max_pexr` (0.5) and the median chl over it (chlx − oc) below `max_chlxr` (0.1), those events are not Syn and go to the bacteria rules (bacteria where stained, above the floor and small enough). In runs with few or no Syn the fit makes a Syn group of the brightest-PE stained events at the top of the bacteria cloud, chl on the bacteria line (EN688 C10N12, 150 m: 828 auto Syn, about 9 expected from the PE run).
  - Partial version (`syn_tail.part_*`, hbac 2026-12-19b): a group not dropped whole but with median PE over the line below `part_max_pexr` (0.6) and chl below `part_max_chlxr` (0.15) loses only its events below `part_drop_pexr` (0.7) PE over the line. EN688 C12N24 (5 m, 250,000 Pro/mL) had one group of 4,406 auto Syn mixing real Syn with the PE tail of the Pro (median 0.54 / 0.11): 55,000 → 17,300 Syn/mL against 18,800 in its Pro run (its PE run is a high-trigger run, 672/mL). Dropping such groups whole (0.55/0.15) took all its Syn. A group limit of 0.7 took 60% of EN617 C17N17's Syn (group at 0.70; 1.32× → 0.53× its PE count).
  - Keep in whole-dropped groups (`syn_tail.keep_*`, hbac 2026-12-20b): a group dropped whole keeps its events with PE over the SYBR line >= 0.8, stain (BL1 - SSC) >= 0 and chl:size >= 1.0. EN688 C08N22's real Syn (PE over the line ~1.0, stain 0.45, chl:size 1.29) shared one group with the PE tail of 330,000 Pro/mL (median 0.45 / 0.08) and were all dropped: 165 -> 784 Syn (PE run 1,605 events, ~1,430 at the usual 0.89). The keep alone (0.8) let back unstained, low-chl:size junk in low-Syn runs (EN688 C07N01 19 -> 64 vs 5 in its PE run, C04N09 4 -> 38, AR39B C13N02 11 -> 47, none hand Syn); with the stain and chl:size limits those stay at 20, 6 and 15. 11 cruises (cached Syn tables, 529 runs against PE-run Syn): scores unchanged (356 within 20%), excess Syn in low-Syn runs 3,398 -> 3,415 events.
  - 11 cruises against the PE-run Syn count (530 runs with > 2,000 Syn/mL; 5 EN688 runs with a bad PE count left out): 35 groups dropped; runs within 20% 408 → 409, runs under 0.5× 9 → 11; 0.05% of hand Syn. Excess Syn in 135 runs with < 500 Syn/mL 16,388 → 7,683 events.
  - Real code: C10N12 828 → 9, C12N15 500 → 53, C07N21 3,158 → 818 (634 of 649 hand kept); EN687 C10N13 and EN644 C19N18 (real dim Syn groups at 0.57 / 0.19) unchanged.
  - Costs and misses: EN688 C08N22 4,093 → 194, under the PE count (1,605 events; 84 of 557 hand kept): there the group mixes the stained extras, probably Pro, with the real Syn. C12N23 unchanged (its extras are barely stained with high PE over the line). Looser limits (0.6 / 0.2) remove real dim Syn in EN687 C10N13/C10N19 and EN644 C19N18.
  - Rejected: a per-event chl:size floor (1.15: runs within 20% 408 → 325, 11% of hand Syn) and a GL4 − GL2 (PE:chl on the green laser) cut (0.3: 2.9% of hand Syn, little gain): real Syn spread over the same range.
- **Syn in SYBR runs, junk under a BL1 valley** (`hbac.syn_bl1valley`, hbac 2026-12-19a): among the run's Syn (at least `min_n` 30), the deepest BL1 density valley (KDE, bandwidth 0.05) with at least `min_low` (20) Syn below and `min_high` (20, and `min_high_frac` 3% of the number below) above. If it is clear (dip below `max_dip`, 0.6) and the lower group's median PE over the SYBR line (pex − op) is below `max_low_pexr` (1.6), the Syn below go to the bacteria rules. Barely stained particles with Syn pigment taper to low BL1 at GL2 − BL1 ~0.7 and pass every Syn rule (EN688 C12N23: 5,810 auto Syn, 50 hand; the group above the valley gives 3,374 Syn against 3,270 from the PE run). Junk lower groups sit at 1.1–1.4 over the line; very PE-bright real Syn whose stain reads low at 2.4–3.0 (AR38, EN627, EN644, EN688 C11N21). Stain does not separate them (both below 0).
  - 11 cruises against the PE-run Syn count, after the tail rule: runs within 20% 409 → 415 of 530, over 1.5× 8 → 4, under 0.5× unchanged (11); 0.18% of hand Syn, partly hand junk (EN617 C21N20: hand 3,291 against 1,622 in the PE run, 1,578 above the valley). Excess in low-Syn runs 7,683 → 6,327 events. The limit is not sensitive (1.4–1.8 the same).
  - The tail rule is still needed: without it the BL1 valley alone leaves 13,412 excess events in low-Syn runs (C10N12, C12N15, C07N21, C08N22, EN720 C16N02 have no BL1 valley).
- **Syn in SYBR runs, per-run fit:** fitted groups above the PE midpoint are Syn only if their mean chl is no more than `syn_gmm.max_chl_below` (0.7) below the brightest-PE group's. Rule Syn inside a dropped group are dropped too (EN688 C08N23 particle groups).
- **Syn in SYBR runs, PE floor kept flat** (`hbac.syn_gmm.min_pexr` 0.3, user call 19 Dec 2026): the fit only sees events at least 0.3 over the SYBR PE line, which is about the bacteria's 99th percentile. Where Syn sit apart from the bacteria (EN688 C12N23) that lets in a thin layer from the bacteria top (632 auto Syn between GL2 − BL1 −0.2 and 0, no hand Syn); where the Syn cloud sits on the bacteria (EN687 C09N05, C07N19, AR92 C18N06, EN720 C16N19) the same layer is the bottom of the Syn cluster. Tested on 11 cruises against the PE-run Syn count (event tables, after the tail and BL1-valley rules), none adopted:
  - Raised flat floor: 0.4 → runs within 20% 415 → 400, 0.5 → 393; hand Syn lost 0.58% / 1.32%. 5% of hand Syn sit less than 0.56 over the line.
  - Floor sloped along the Syn cluster (slope −1 in GL2 − BL1 vs BL1, anchored at the run's Syn BL1 median): 0.3 → 411 runs, 0.35 → 405. It drops the low-PE wedge left of the Syn but cuts real dim Syn where they sit on the bacteria.
  - Floor following the bacteria top (slope −0.25): at 0.4 neutral against the PE runs (424 vs 421 runs within 15% of 0.89; 13 runs closer, 14 further: C12N23 1.03 → 0.90, EN644 C19N18 1.12 → 0.80, but EN687 C09N05 0.87 → 0.74, AR92 C18N06 0.84 → 0.77); at 0.3 it lies on the flat floor (2 runs change, about 180 fewer excess events in low-Syn runs).
  - Not tested: a per-run floor from a density valley between bacteria and Syn, or a sloped zone that also admits the dim, more stained Syn trailing below the floor toward high BL1 (hand Syn there in all runs plotted; auto misses them).
- **Reference for SYBR-run Syn:** the same sample's PE run (CHL run for deep samples), not the SYBR hand gates. SYBR runs see about 0.89 of the PE-run Syn (cruise medians 0.80–0.91, 535 runs). SYBR hand Syn gates often over- or undercount: AR92 C20N02 (201.6 m) hand 243 against about 24 expected from its CHL run, the hand Syn a patch on the bright edge of the bacteria with PE 1.3 log below the CHL-run Syn; EN687 C13N19 hand 12.6× its PE run; EN617 C21N20 hand 3,291 against 1,622; in many EN688 SYBR runs no hand Syn gate was drawn.

### 10 Low-chl Euk-like (live only)

Identity uncertain.
- **Rules:**
  - The Euk rules, with no PE.
  - Size from Syn + 0.25 to Syn + 1.0 (`dim_euk_size_above`).
  - chl:size between the detritus cut and `dim_euk_max_chlSSC` (0.8).
  - At least `dim_euk_min_n` (200) such events, and cells, not the trigger pile.

  Off in preserved runs (`dim_euk_class` = false).
- **Tables:** own column `Euk_like_low_chl`, not in Euk.

### 11 Syn clump

- **Routes:** the catch-all (events with crypto neighbours, more than `catchall_crypto_margin` above the crypto cut, with a Syn-type spectrum and Syn PE:chl, with PE and chl several Syns' worth; `catchall_syn_clump_class`); the catch-all again for any unassigned event, whatever its neighbours, that meets the rules below with PE more than `syn_clump_any_neighbour_min_PE` (0.3, about 2 Syns) above the file's Syn median GL2 (one Syn's PE on a large particle stays Syn on particle); and Euk with Syn with several Syns' PE on the Syn line (class 5 above).
- **Rules:**
  - Pigment and PE present.
  - Larger than Syn + `peeuk_size_above_syn`.
  - chl:size above the detritus cut.
  - BL2:GL3 at or above the crypto cut.
  - PE:chl within `syn_PEchl_tol` of Syn.
  - PE (GL2, BL2-estimated where GL2 saturates) at most `syn_clump_max_PE_above_syn` (1.5, about 30 Syns) above the file's Syn median GL2. Brighter events leave class 11: unassigned from the catch-all, class 5 from the Euk-with-Syn route.
- **Type:** the Syn type.
- **Tables:** own column `Syn_clump`; not in the Syn counts.

### 12 High side-scatter nano-Euk (possible coccolithophore)

No PE; FSC and chl of ~4–6 µm Euks but 10–30× their side scatter (HRS2303, AR77, AR95, EN727, AR92 18 Aug and others). Identity not confirmed. Runs before `large_euk`. Live and preserved runs; settings `class12.*`.
- **Candidates:** classes 0 and 1 without PE, FSC in `fsc`, chl:size above `min_chlsize`, chl (merged with GL4) `chl_above_floor` above the BL3 floor; FSC-saturated events, bursts and late starts left out.
- **dS:** each candidate's size above the `ref_prc` (30th) percentile size of the file's no-PE Euks in the same FSC × chl cell.
- **2-D group** (`c12_group2d`; user calls 19 Dec 2026). Replaces the dS valley gate, which merged EN727 and AR77 blobs at dS ~0.8–1.0 into the Euk tail and missed ~40% of their files.
  - Blob peak: densest spot on chl vs size of candidates with dS above `dS_cand` (0.7), size above `min_size` (0.6), chl below `ceil` (2.8). Euk mode: densest spot of class-1 candidates with dS below `euk_dS` (0.5).
  - Events within `strip` (0.3) of the Euk-mode → blob axis are projected on it; the smoothed histogram must dip to at most `max_ratio` (0.6) of the blob's peak.
  - Class 12: candidates beyond the dip, within `strip_sel` (0.35), dS above `dS_sel` (0.4); at least `min_group` (15), at least `min_peak_n` (15) within `r_peak` (0.2) of the blob peak, median dS at least `min_median_dS` (0.7).
  - Both 15-event minimums apply to runs of `vol_ref` (0.4 ml) or more. Smaller runs scale them by analysed volume (header VOL), never below `min_floor` (6) (v2 and discrete 2026-12-19c). AR95 Pro runs analyse 0.15 ml against 0.4 ml for Euk runs. Where the paired Euk run had a group, the Pro run had the same high-dS events per ml but a group of about 13, so it failed the fixed minimum (376 of 377 failures on the peak count). Scaled: AR95 Pro runs with a group 106 → 483 of 1483, mean 10 → 32 /ml (Euk runs 40); AR92 summer Pro runs 0 → 2 of 1094. Holdout against 19a: only four AR95 Pro runs (agreement −0.0008 to −0.006, events moving from Euk to class 12) and one preserved Pro run (−0.0003) change.
- **Sparse tier** (`c12_sparse`; user idea and call 19 Dec 2026), only in files without a group: candidates with dS above `sparse_dS` (1.2) and chl at least `sparse_margin` (0.3) below the file's Euk chl-size curve (class-1 medians in 0.1 size bins, extended with the straight-line slope); at least `sparse_min_n` (3). `class_meta.class12.tier` = 2.
- **Test segments** (event tables, every file; Euk runs, current gate → new): HRS2303 159 → 153 /ml; AR77 239 → 270; AR95 44 → 41; EN727 37 → 44 (26 Jan 00–14h: 354 of 354 files, was 200); AR92 2.8 → 5.8; EN695 (winter) 1.1 → 0. Sparse tier, in files without a group: 22–25 /ml on HRS2303/AR77 (thin edges of the cluster), 2–8 on EN727/AR95, a floor of 0.2–0.5 on EN695/AR92.
- **Hold-out** (against 18b): live median agreement unchanged, no pass/fail change, largest single file ±0.007; preserved set means within ±0.0003.
- **Size:** FSC-H culture calibration (`volume_file` `class12_volume`), not SSC (`pt_transfer/CALIBRATION_SUMMARY.md` section 8).
- **Tables:** own columns `Euk_high_SSC_*`, not in Euk; sparse-tier files in `Euk_high_SSC_sparse_*` (preserved: `euk_high_ssc_sparse_*`), not in `Euk_high_SSC_*`.

## Syn types

Classes 2, 5, 8 and 11 carry a type from BL2 − GL2:
- 1–4 = A–D in order of BL2 − GL2;
- 5 = ambiguous;
- 9 = spectrum not usable.

Fixed windows `syn_type_edges` apply, with the type-A edge moved for dim Syn. Where a file has at least `syn_mix.min_n` typed class-2 Syn, a per-file mixture (`syn_mix`) replaces the windows: events with no type posterior of `syn_mix.pmin` (0.8) or more are ambiguous. Preserved edges and positions are shifted by +0.06. Details in `SYN_TYPING.md`.
- **Keeping a type** (`syn_mix.c_min`, since v2 2026-12-23b): the mixture drops a type only when dropping it costs less than both `pen` × log n and `c_min` (0.05) × n. With `pen` × log n alone, files of 500–2,000 Syn lost real types that bigger files of the same water kept (AR29: C, about 35% of Syn, dropped in 65% of mixture files).
- **BL2 590/40 period** (`syn_type_590`, since v2 2026-12-23a): runs dated before 1 Jul 2018 (EN608, AR28B, AR29; the date is `crypto_abs.bl2_590_until`) had BL2 590/40, which passes less of the Syn PE emission than 575/36. All Syn modes sit 0.15–0.19 lower on BL2 − GL2, and the beads cannot correct it. Positions and edges are mapped to 590 units, x590 = (x − 0.173) / 1.088: positions A–D −0.60 / −0.37 / −0.16 / +0.25, edges −0.53 / −0.25 / +0.02. The type letters mean the same populations as later.

## Flags (class 0, except 10)

The first that applies, in this order: 1, 2, 3, 5, 4. Split-Syn parts (6–9) always replace the others.

| Flag | Meaning |
|---|---|
| 1 | Syn-pigment particle with low chl: Euk with Syn far below the Euk chl-size line |
| 2 | Below the Euk chl gap at the trigger edge |
| 3 | Trigger-noise pile at the chl edge (capped pre-2019 files; the pile found by the Pro-in-Euk-run test) |
| 5 | Euk cut by the per-file Euk chl:size cut |
| 4 | Pro-like in a file run without Pro settings (Pro lower bound) |
| 6 | Split Syn: green part merged into the preceding blue part (not counted) |
| 7 | Split Syn: unpaired green part with a Syn-type spectrum (own Syn count in the live AttuneTable) |
| 8 | Split Syn: unpaired blue part (not counted) |
| 9 | Unpaired green part, not Syn-like (not counted) |
| 10 | Long-pulse Euk (live only; class 1 or 12, which it keeps): chain-forming diatom index, see below |

**Flag 10, long-pulse Euks** (`long_pulse`, v2 2026-12-19d; user OK 19 Dec 2026). Reference Euks: class 1 or 12, unflagged, raw chl height at the GL4 position (file GL3 before Aug 2019) above `min_chl_H` (100) and not saturated, at least `min_ref` (50) in the file. Those whose SSC log10(area/height) is more than `min_excess` (0.45) above the reference median get flag 10. Not set in green-laser-loss files or preserved runs.
- 11 whole cruises (EN695, AR66B, AR92, AR95, AR104, EN727, AR77, HRS2601, AR34B, AT46, AE2426) against matched IFCB samples (236–453 per cruise, within 12 min): partial Spearman r with IFCB centric chain-formers 0.39–0.86 (median 0.69), with Attune Euk rate, IFCB nanoplankton mix and single pennates held fixed; positive with 95% block-bootstrap CI on every cruise. Colonial pennates (*Pseudo-nitzschia*, *Thalassionema*) 0.53 (10 of 11); single pennates, Bacillariophyceae, flagellates, detritus, fiber ≤ 0.15, ciliates 0.21, dinoflagellates 0.17. The chain link rises from an excess of ~0.1 and peaks at 0.6–0.75.
- An index, not a count: flagged events per ml are 0.15–10× the IFCB chain count (median ~1.8): blooms catch part of the chains (EN695 0.15), and a background of other long events stays outside them (AR92, HRS2601).
- No pennate flag: no pulse-length band tracks single pennates or Bacillariophyceae (small elongated diatoms) better than chains (partial r 0.2–0.27 at excess 0.15–0.35, chains 0.41–0.46 there).
- Two cells in one trigger window raise A/H by at most +0.30, and the long fraction does not rise with event rate: not coincidence. A and H are fine in the AR92–AR98A width-threshold period.

## Trigger-edge piles

Noise and particles pile up just above each trigger (`trigger_edges`, per file), within about 0.15–0.3 log, where they overlap the dimmest real cells. Every class meets this pile. The rules that deal with it, by trigger:

| Trigger | Rule | Class section | Kind | Runs |
|---|---|---|---|---|
| chl (BL3) | Capped trigger-noise pile, pre-2019 files: left out of every rule | Order, step 2 | fixed per file | both (v2 step), where files are capped |
| chl | Euk chl gap: deepest density minimum between the pile and the Euk peak | 1 Euk | per-file boundary | both (`euk_gap_mid_cluster` refinement live only) |
| chl | Euk chl:size cut only where a low chl:size pile is found (`pile_gate`) | 1 Euk | conditional | live (preserved runs cut without the gate) |
| chl | Pro in Euk runs: not Pro if the population is the pile (flag 3) | 7 Pro | conditional | live (`pro_in_euk_runs` off in preserved) |
| chl | Floor-pile valley below the Pro peak (`pro_floor`) | 7 Pro | conditional | preserved |
| chl | Dominant Pro basin re-measured without the trigger band (`nope.pro_trigger_band`) | 7 Pro | conditional | both |
| chl | Trigger pile under a Pro peak, against a Gaussian Pro tail (`nope.pro_strip_*`) | 7 Pro | conditional | both |
| PE (GL2) | Faint group at the PE trigger below the Syn (`pe_syn_trim`) | 2 Syn | conditional | preserved PE runs |
| stain (BL1) | Bacteria floor above the BL1 trigger (`hbac.bact_floor`) | 9 Bacteria | fixed | preserved SYBR runs |
| stain | Pro at least 0.3 above the BL1 trigger (`hbac.pro_min_above_bl1_edge`) | 9 Bacteria | fixed | preserved SYBR runs |

**Fixed or conditional.**
- A fixed cut fits where the pile is instrument noise found in every run and the cells sit well above it. In SYBR runs the LNA bacteria mode is about 0.5 above the BL1 trigger, so the floor takes only the cloud's edge (0.17% of hand bacteria over 753 runs).
- A conditional test fits where the cells often reach the trigger themselves. Much of a Pro cluster can sit on the chl trigger, so a fixed cut would remove real Pro wherever there is no pile (EN720 pro C19N15 under the Dec 2026 mirror test). These rules cut only where the data show an excess: a valley, a pile population, or more events in the band than a Pro cluster at the classifier's own chl-spread limit (SD 0.3) would put there.
- A tail-based test would not suit bacteria: the bacteria peak is so large that a pile of a few thousand noise events would rarely count as an excess, and noise would stay as bacteria.

**Shared by both kinds.** The band is unassigned, not moved to another class. Limits come from the data's own structure (a valley, a density minimum, a tail model), not from where hand gates stop: hand gates treat the trigger strip differently from run to run and between gaters.

**Open.**
- The bacteria floor rises at small SSC (the pile reaches higher there); the Pro band is flat. The Pro events cut so far have median size about −1.9 to −2.0, the small end of Pro. Whether the Pro pile also rises at small size is not checked.
- 3–8% of LNA bacteria sit within 0.15 of the BL1 trigger, in the pile. Dim LNA counts near the trigger cannot be checked against hand gates, which also stop above the pile.

## Preserved-run settings that differ from live

- **PE detected:** PE:chl above the run's Euk autofluorescence mode + `euk_af_above_mode` (fallback `pe_min_PEchl` −1.3); `peeuk_min_GL2` 0.35.
- **Detritus cut:** `detritus_max_chlSSC` 0.6 for every class but Pro (Pro 0.04, as live).
- **Euk chl:size cut:** applied by the wrapper after its Pro steps (`euk_chl_in_v2` false), without the pile gate.
- **Off in preserved runs:** Pro in Euk runs, class 10, the green-laser signal-loss step (`greenloss.on`) and the large-cell rescue (`large_euk.on`).
- **Syn defaults** and Syn-type positions shifted for preservation.
- **Mixture refit without detritus** when the Syn reference lands above Syn size (`split.refit_min_chlSSC` 0.2; see 2 Syn).
- **Wrapper's Syn size:** v2's Syn reference (`info.rule_ref.syn_size`); its steps that use the run's Syn need `wrapper_min_syn_n` (20) Syn.
- **Euk with Syn needs detected PE** (`euksyn_need_pe`).
- **Euk with Syn above every Syn spectrum is class 6** (`euksyn_pe_shift`).
- **SYBR carryover correction (`sybr_comp`, step 31):** phyto runs made after SYBR-stained hbac runs pick up stain in large cells during the run; its emission reaches BL2 at 5.6 × BL1-H (bacteria in hbac runs, same voltages). The crypto low/high split (BL2:GL3, the 2D split's BL2:BL3) and the BL2-based PE estimates where GL2 saturates use BL2 − 5.6 × BL1-H (linear, at least 10% of BL2). Euk and Syn rules keep raw BL2. 249 preserved hold-out runs: +67 events agreeing with the hand LowP/HighP gates, 20 runs better, 2 worse (−3, −1).
- **SYBR drift flag:** `class_meta.sybr_drift` holds the rise in large-cell log(BL1-H/GL4-H) from 20–40% to 80–100% of the run (large Euks and cryptos), its maximum (`value`), `flag` (above `sybr_comp.flag_min` 0.25) and `corrected`. See README, "Preserved runs: SYBR carryover".
- **Fixed crypto cuts (`crypto_abs`, step 32) off:** preserved crypto spectra are shifted by preservation and SYBR carryover.
