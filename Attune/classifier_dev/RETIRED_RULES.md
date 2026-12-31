# Retired classifier rules

Rules removed from the classifier code because they were off (decided 28 Nov 2026, classifier review step 6, 30 Nov 2026). Each entry gives:
- what the rule did;
- what it was tested on and why it was left off;
- where its code was;
- where its results are written up.

All of them are in commit `9ceac0e`, the last commit with the code. To read one: `git show 9ceac0e:Attune/classifier_dev/assign_class_v2.m` (settings in `classifier_config.m` and `discrete/discrete_config.m` at the same commit).

## Crypto two-group fit in PE and spectrum (`crypto_split_method = 'gmm'`)

- **What it did:** split crypto-type events into dim (3) and bright (4) with one two-component Gaussian fit on [PE in Syn equivalents, BL2:GL3 − Syn].
  - The split was accepted when both groups were populated, compact and separated, and the dimmer group was the more red-shifted (`crypto_split_min_n`, `crypto_min_group_n`, `crypto_max_sd_PE`, `crypto_max_sd_dB`, `crypto_robust_compact`, `crypto_min_sep`, `crypto_min_dB_offset`).
  - Without an accepted split, a single compact group was labelled by its median PE, with outliers beyond `crypto_outlier_sd` robust SDs taking the other label. Diffuse groups were split event by event at the 10-Syn PE floor.
- **Why off:** replaced by the two-step rule (`'gmm2d'`, 28 Nov 2026), now the only method, for live and preserved files:
  1. red-shifted spectrum = dim;
  2. then a PE fit among the main-spectrum events.

  The single fit picks either the spectral or the PE split and can miss the other (AR77 Sample(43)). The preserved spectral gap had looked closed only because of GL2-saturated events.
- **Code:** `assign_class_v2.m`, the `else` branch of `if specsplit` in the crypto split (about 90 lines); `info.crypto_gmm`, `info.crypto_split.single_group`. In files with fewer than `min_ref_n` Syn that branch had no spectrum to fit and reduced to the PE floor. That fallback is kept.
- **Results:** README "Single crypto group"; "Dim/bright crypto split: robust compactness"; "Two-step rule, live and preserved".

## Per-file red/main crypto cut (`crypto_red_valley`)

- **What it did:** cut red-shifted (3) from main-spectrum cryptos at the density valley between two Gaussian components on BL2:GL3, per file.
  - The components had to pass `crypto_red_min_sep`, `crypto_red_min_D` and `crypto_red_min_frac`.
  - The cut was kept within `crypto_red_bounds`.
  - With one group only, the cut was set at least `crypto_red_margin` below a main mode. Local function `red_valley`.
- **Why off:**
  - It tracked EN727's drift, but jumped between −0.70 and −0.90 from file to file in AR77, and was rejected in 52 of 60 AR95 files.
  - The fixed cut (now −0.70 against the window Syn, `crypto_red_dB_ref`) falls in the gap in all three cruises.
- **Results:** README "Cryptos: spectral dim/bright split …", "Per-file or pooled cut".

## Saturated cryptos following the red group (`crypto_sat_follow`)

- **What it did:** made GL2-saturated cryptos with a red BL2:GL3 dim when:
  - the file's unsaturated red group reached GL2 saturation (`crypto_sat_reach`, `crypto_sat_min_n`);
  - the main group did not;
  - and the saturated events' median spectrum was red.

  The catch-all cryptos followed the same rule.
- **Why off:** written for AR70B Samples 50 and 28, which turned out to be an artifact of the all-Syn spectral reference. With the window-Syn reference it fires in one preserved run (39 events) and no live file.
- **Results:** README "Saturated cryptos following the red group".

## Crypto spectral mixture (`crypto_spec_mix`, `crypto_mix.*`)

- **What it did:** per-file two-type EM along BL2:GL3 (against window Syn) for red vs main, in place of the fixed cut, catch-all included.
  - Positions `mu0` [−0.88 −0.51] ± `win` 0.12.
  - Widths by brightness band (`band_edges`, `band_sd`, fitted on 20 live cruises).
  - Outlier term `p_out` 0.02 over `range` 1.8; `alpha` 0.5; at least `min_n` 10 events.
  - Local functions `crypto_mix_fit` and `crypto_mix_red`.
- **Why off:** it did not beat the fixed cut (preserved hand match, all sets: 0.949 vs 0.951). In preserved runs the red position often sat at its upper limit, so preserved would need its own `mu0`.
- **Results:** README "Crypto spectral mixture".

## Euk-with-Syn PE ceiling (`euksyn_max_syn_PE_prc`)

- **What it did:** made Euk with Syn (5) Euk (1) when its GL2 was above the file's Syn GL2 percentile (BL2 against the Syn BL2 percentile where GL2 saturates).
  - It ran after class 6, Syn on particle and the catch-all.
  - The preserved wrapper's `cryptokeep` skipped the events it moved (`info.trace.euksyn_bright`). That exclusion is removed with it.
- **Why off:** tested at the 99th percentile (setting 0 = off). Live PE-euk totals moved toward the old classes, but merged agreement changed by at most 0.0005. Of the 3,319 preserved events it moved, more than half were hand "none" (1,773).
- **Results:** README "Euk with Syn PE ceiling".

## Spill floor by MAD only (`peeuk_spill_method = 'mad'`)

- **What it did:** set the PE-euk floor on large particles at the large Euks' PE:chl-vs-chl trend plus `peeuk_spill_sd` robust SDs. It had no cap at the residual valley.
- **Why off:** where the large-Euk set holds PE euks and particles, the SD widens and the floor sits above every crypto (AT46 C17N02 preserved CHL: 12 auto vs 383 hand PE euks). The valley cap (`'valley'`) is now the only method.
- **Results:** README "PE euks: spill floor at the residual valley".

## Small-Euk PE noise floor (`syn_PE_noise_*`)

- **What it did:** raised the Syn PE floor to a percentile of small Euks' GL2.
- **Why off:** its settings were never defined, so it never ran in the current code. Using all Euks, it removed Syn in summer files: at that step the Euks still hold cryptos, and large Euks show chl spillover in PE. Using only small Euks, it removed none of the pile and cut real Syn in 3–4 files.
- **Results:** README "Euk no-PE noise floor".

## Junk-first second pass (`burst_first`)

- **What it did:** live runs with a time burst, late start or start transient were classified again with those events left out of split-Syn pairing, the green-loss tests and the Euk autofluorescence cut (`pre_drop`). Later steps still saw them.
- **Why off:** replaced by `time_drop` (v2 2026-12-30b), which classifies only the kept events, so the junk is out of every step. HRS2303 2May2023(3) Sample(9): with the burst in, the Euk chl gap sat at chl 0.43 and cut 249 small Euks.
- **Results:** CLASSIFIER_RULES.md, "Only the kept events are classified".

## Settings removed without code

- `catchall_peeuk_det`: never read. Catch-all PE euks get the detritus test through `class_rules`.
- `cfg.preserved`: never read.
