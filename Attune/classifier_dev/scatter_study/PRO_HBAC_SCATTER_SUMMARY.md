# Are Pro and bacteria (Hbac) side scatter real? (7 Dec 2026)

**Short answer.** Yes, for nearly all Pro-setting runs (live and preserved). Pro SSC sits well above the electronic noise floor and above the SSC trigger. It is about 4x dimmer than the 0.5 µm bead. Its file medians are precise and behave like a cell property: there is a diel cycle, and they track Syn size across files. Per-event SSC is noisier but still mostly real.

Scatter becomes unreliable only where the Pro cloud sits on the SSC trigger. That happens in about 5 of 105 runs: some summer shelf-break files at dawn and a few preserved runs. In those runs the size-based Pro rules work on a truncated distribution.

The weakest part of Pro measurement is chl (BL3), not scatter. In summer files the Pro cloud is cut by the BL3 trigger, and that, not scatter noise, is what lowers the SSC–chl correlation.

FSC carries no Pro signal. GL1 (OD2 scatter) is at its floor for Pro, but the size merge never uses it at Pro sizes.

**Where things are.** The study scripts are committed in `classifier_dev/` (`pro_scatter_*.m` and `bac_scatter_*.m`) and in this folder (the noise scripts). Survey outputs, figures, per-file tables and the one-off check scripts (`split_pair_check*.m`, `width_*.m`, `ar98a_*.m`, `fcstext.py`, `wt_*.py`) are in the git-ignored `classifier_dev/output/pro_scatter/`. File names below without a path are there.

## Data and method
- Scripts (committed):
  - `classifier_dev/pro_scatter_file.m`: one run. It checks the file exists before `fca_readfcs`, classifies the run, and summarises raw H/A/W.
  - `pro_scatter_survey.m`: runs that over the list below.
  - `pro_scatter_plots.m`: figures and the per-file table.
- Runs:
  - all 80 live Pro-capable hold-out files (`pro_measured` 1) from AR78, AR79, AR82A, AE2426, AR92, AR95 and HRS2609;
  - all preserved `pro` hold-out runs (EN617 to AR92);
  - one standard live run and one CHL preserved run per cruise;
  - EN720 C07N06 pro.
  - Total: 186 runs. Of these, 105 have ≥100 Pro by both the classifier and the reference (hand gates or old classes); 119 have ≥100 classifier Pro.
- Pro groups:
  - classifier class 7 (`assign_class_v2` live, `assign_class_discrete` preserved);
  - reference Pro (old classes live, rebuilt hand gates preserved). The two agree on every number below to within a few hundredths, so the conclusions do not depend on the classifier.
- Noise floor, checked at both SSC voltages (revised 7 Dec 2026; the first version did not account for voltage). See "SSC noise at 220 and 260 V" below. In short:
  - An event with no scatter pulse (SSC-W 0) reads SSC-H = 0, or under 100 raw at 220 V. At 260 V such events read exactly 0.
  - Real pulses start at ~100–300 raw at both voltages.
  - The noise floor is therefore ≤100 raw and does not rise with SSC voltage. The live trigger (300 raw at 220 V) is ~3x above it; the preserved trigger (900 raw at 260 V) is ~9x above it.
- Files:
  - `pro_scatter_representative.png`: raw SSC vs chl and SSC histograms for AE2426 08Nov Pro(7), AR95 19Oct Pro(16), AR92 17Aug Pro(26), AR38 C14N03, EN720 C07N06, HRS2609 15Aug Pro(11) and EN627 C17N08.
  - `pro_scatter_survey.png`: all runs.
  - `pro_scatter_files.csv`: one row per run.
  - `output/pro_scatter_survey*.mat`: survey output.

## Findings

**1. Every Pro run triggers on scatter.** The triggers are AND_SSC plus AND_BL3, so every recorded event has SSC above the SSC trigger. No noise-only scatter events are possible in these runs. The question becomes how far Pro sits above the SSC trigger ("headroom").

| setting | runs | SSC trigger (1 µm bead units) | Pro median above trigger (log10) |
|---|---|---|---|
| live 220 V, trigger 300 (AR82A on) | 42 | -2.26 | 0.62 (0.30–1.0) |
| live 220 V, trigger 100 (AR78/AR79) | 16 | -2.73 | 1.16 (1.07–1.27) |
| preserved 260 V, trigger 900 (most) | 52 | -2.39 | 0.69 (0.21–1.7) |
| preserved 260 V, trigger 300 / 220 V, 300 | 13 | -2.79 / -2.26 | 1.24 / 0.84 |

- Pro median size is -1.57 to -1.70 bead units (range -1.45 to -2.2). That is 0.6–0.7 log above the usual trigger.
- The estimated fraction of Pro below the SSC trigger (lognormal fitted to the bright side of the distribution) is under 1% in 92 of 105 runs.
- It is over 5% in 5 runs:
  - AR92 17Aug Pro(3): 6%
  - HRS2609 15Aug Pro(11): 7%
  - HRS2609 15Aug Pro(7): 6%
  - AR39B C14N07: 15%
  - EN627 C17N08: 39%
- All of these are small Pro (size ≤ -1.87), mostly at dawn or in warm summer water near the shelf break.
- OD2 filter: every Pro run here (preserved runs included, made 2022–2026) used the current layout, with OD2 on GL1 and plain SSC. So the OD2-on-SSC era never applies to Pro.
- GL1 for Pro is at its floor (median 47 raw against 75 for Syn). The size merge uses GL1 only above 0.5x the 1 µm bead, so it does not affect Pro.

**2. Most of the Pro SSC spread is real.**
- Pro SSC robust SD is 0.19 (0.15–0.24).
- Bead SSC spread is 0.035–0.06 for the 0.5 µm bead at ~7,800 raw (Pro: 1,000–3,000 raw at 220 V).
- If measurement noise is shot noise, scaling the bead spread to Pro brightness gives ≤0.1. That leaves a cell-to-cell spread of ~0.16, so one event's SSC is about ±25–30% noise.
- Electronic noise (about 100–200 raw SD, from the bead HV sweep; see the bacteria section) adds 0.02–0.07 log at 1,000–3,000 raw. Total noise is then ≤0.12 log, leaving a cell-to-cell spread of at least ~0.15 at the median. Dawn Pro near the SSC trigger (300 raw) are noisier per event.
- File medians come from thousands of events and are precise to under 0.01 log.

**3. SSC correlates with chl within Pro, but the correlation is a weak test.**
- Spearman ρ(SSC, BL3) is 0.57 for Pro in live runs and 0.46 in preserved runs; for Syn it is 0.63–0.65.
- Identical beads already give 0.0–0.5, because a particle's position in the laser beam moves both signals together. So ρ alone cannot tell real cells from noise.
- Across runs, Pro ρ falls as headroom falls (Spearman 0.78) and as the truncated fraction rises (-0.68). The low-ρ runs (0.05–0.3: AR92, HRS2609 summer, EN627) are the ones squeezed by both triggers. In AR92 and HRS2609 the Pro cloud has a vertical left edge at the BL3 trigger.
- EN627 C17N08 is the only run where Pro scatter looks like noise:
  - ρ is -0.06;
  - the histogram piles up at the SSC trigger;
  - "Pro" is 1.3 log below its Syn.
  - These are Feb 2019 samples run in Mar 2025. The hand gates agree with the classifier, so whatever this group is, its scatter is trigger-limited.

**4. Pro scatter behaves like a cell property.**
- **Diel cycle (live runs, local solar hour):**
  - Pro median size is -1.79 at dawn (03–09 h) and -1.51 in the afternoon (13–19 h). That is a 0.28 log, ~1.9x scatter rise over the day, the expected Pro division-cycle pattern.
  - Syn changes less: -1.35 to -1.26.
  - Pro minus Syn goes from -0.42 to -0.25.
- **Pro size follows Syn size across runs:** Spearman 0.78. Pro minus Syn is -0.35 (5–95%: -0.55 to -0.15).
- **Nearshore vs offshore:** south of 40.2 N, Pro is larger (-1.57), has more headroom (0.83) and a higher ρ (0.60). On the shelf and shelf break it is smaller (-1.70), with headroom 0.62 and ρ 0.36. This is confounded with cruise and season: the summer AR92/HRS2609 runs are at 40.2–40.7 N.

**5. FSC is useless for Pro.**
- Pro FSC-H median is 1,281, against 2,391 for background events, and 5% of Pro read 0.
- ρ(SSC, FSC) is 0.05 for Pro and 0.42 for Syn.
- FSC is not in the classifier's size feature, so nothing changes. FSC should not be used for Pro size anywhere.

## SSC noise at 220 and 260 V (added 7 Dec 2026)
The first version measured the noise floor only in 220 V bead runs and applied it to 260 V preserved runs unscaled. Checked since with three sources.

**1. The 2026 settings evaluation** (`\\sosiknas1\lab_data\Attune\2026_settings_evaluation`; scripts `ssc_noise_settings.m` and `ssc_noise_lowtail.m` in this folder). Bead runs at SSC 220 V and 260 V, with every other voltage the same, triggered on BL3 (OR) or AND_SSC with OR_BL3. Plus seawater runs triggered on BL3/GL2 only (`underway_original`, 220 V).

| SSC-H (raw) | 220 V bead runs | 260 V bead runs | 220 V seawater (OR trigger) |
|---|---|---|---|
| exactly 0, SSC-W 0 | 1,260–1,561 | 1,116–1,672 | 50 |
| 1–100, SSC-W 0 | 16–19 | **0** | 16 |
| 100–300 | 7–10 (W ~12) | 1–4 (W 3–8) | 49 (W ~10) |
| 300–1000 | 13 (W 34–40) | 2 (W 2–41) | 297 (W ~21) |

- With no scatter pulse, SSC-H reads 0, or under 100 raw at 220 V. Across 16 seawater runs, the 99th percentile of no-pulse heights is 90–99 raw.
- At 260 V there are no no-pulse heights above 0 at all.
- So the electronic floor is ≤100 raw at both voltages. It does **not** scale with detector voltage the way particle signals do (k ≈ 8.5, ×4.1 from 220 to 260 V). If it did, 260 V would show no-pulse heights up to ~400 raw.
- Short real pulses start between 100 and 300 raw at both voltages.

**2. The 2019/20 hv sweep** (`bead_hv_experiment2`, SSC 150–270 V, same beads; script `ssc_noise_hv_sweep.m` in this folder). Low events (more than 1 log below the 0.5 µm bead) rise with voltage, from a median of 110 raw at 220 V to 300 at 260 V. Their widths rise too (median 4 to 55), so they are small real particles moving up with gain, not noise. That fits the 2026 runs.

**3. The survey itself**, as the fraction of events with SSC-W under 30 (short or no scatter pulse):

| setting | background events | Pro |
|---|---|---|
| live 220 V / trigger 100 (AR78/AR79) | 38% | 3% |
| live 220 V / 300 (AE2426, AR82A, HRS2609) | ~50% | 1–11% |
| preserved 260 V / 900 | 0.7% | 1% |

- SSC-W is essentially not recorded in the AR92 and AR95 live files (0 for Syn too), so those cruises are left out of this measure.
- The flag for `assign_class_v2`'s `noblue_max_SSCW` rule on those cruises is in the last recommendation.

**Consequences:**
- Pro scatter is far above the noise floor in every setting: Pro medians are ~1,000–3,000 raw at 220 V and ~3,000–7,000 at 260 V.
- **The 260 V / 900 preserved setting is the cleanest.**
  - Its trigger is 9x the noise ceiling in raw counts.
  - It is still at a small particle size: -2.39 bead units, against -2.26 for live 220 / 300. In particle terms, 260 V / 900 equals ~220 raw at 220 V.
  - Short-pulse background is under 1%.
- 220 V / 300 sits 3x above the noise ceiling.
- 220 V / 100 sits at the noise ceiling, and its background is full of short-pulse events.

## Representative runs
- **AE2426 08Nov Pro(7)** (live, 220/300): 3,775 Pro, 0.82 log above the trigger, ρ 0.61. The bright side of the SSC histogram is cut sharply where Syn begins: that edge is the Syn boundary, not noise.
- **AR95 19Oct Pro(16)** (live): 0.57 log above the trigger, symmetric SSC histogram, ρ 0.57, nothing lost.
- **AR92 17Aug Pro(26)** (live summer): 0.51 log above the trigger, scatter clean. The cloud is cut by the BL3 trigger, so the limit is chl.
- **HRS2609 15Aug Pro(11)** (live summer, worst live run): 0.30 log above the trigger, ~7% lost, ρ 0.22.
- **AR38 C14N03** (preserved, 260/900, trigger 2.4 log below the 1 µm bead): no Pro by the classifier at this seed and none in the hand gates. The SSC–chl plane has no Pro cloud, only the detritus band along the chl trigger. The seed flip in the review named part of that band Pro.
- **EN720 C07N06 pro** (preserved): 17k Pro, 0.87 log above the trigger, ρ 0.70, the cleanest example. The 177 events that moved in step 23 are on the dim chl edge, not the scatter edge.
- **EN627 C17N08** (preserved): the one run where Pro scatter is trigger-limited (see 3).

## What this means for the Pro rules
- **Size limits relative to Syn are physically meaningful.** Medians are precise and well above the trigger, so component sizes are not noise.
  - `pro_min_size_below_syn` (0.1): real Pro sit 0.15–0.55 below Syn. In afternoon live runs Pro come within 0.09–0.13 of Syn (h panel), so this limit can reject real large afternoon Pro. Expect that failure at 14–18 h, not at dawn. A few preserved runs (f panel, Syn about -1.3) have Pro medians at or above Syn's. Those Pro passed the rules, presumably through the routes that are not component-level (large Pro, slice and adjacency).
  - `pro_max_size_below_syn` (1.1) and `pro_max_size_abs` (-1.15) are far from where real Pro sit.
- **Truncation biases the measured size at dawn and in summer.** Where Pro sit within ~0.4 log of the SSC trigger, the component's mean and SD come from a truncated cloud. The mean is biased up and the SD down: `pro_max_sd_size` (0.45) passes too easily, and the BL3 compactness test (`pro_max_sd_BL3` 0.4) suffers the same way from the BL3 trigger. The SSC trigger is in raw counts, so it sits at different bead-unit sizes by setting: -2.26 live and -2.39 for preserved at 260/900. A size limit near -2.3 would mean different things in different runs.
- **`chlSSC` (chl:size):** both terms are measured, but in summer and dawn runs both are truncated at their triggers. That squeezes Pro's chl:size spread. Limits near the Syn chl:size are safe; limits at the dim edge are not.
- **Seed flips** (the shelved work) are not caused by scatter noise. AR38 C14N03 has no Pro; the flips come from mixture components on detritus or noise at the chl trigger. AR95 Pro(16) Pro have clean, untruncated scatter (0.57 log of headroom, nothing lost).
- **Downstream Pro size and volume:**
  - Population medians are usable when headroom is ≥0.4 log. Over 0.4 log, the estimated truncation is ≤2% and the median is barely biased.
  - Flag or treat with care runs where it is under 0.4 log (or the lost fraction is over 2%). There the median is biased high, by up to ~0.05–0.1 log at 7% loss, so dawn Pro volume is overestimated and the diel amplitude damped. 13 of 105 runs exceed 1% lost.
  - Per-cell size distributions are about ±25–30% noise per event, so any size-distribution product for Pro is broadened by measurement noise.

## Recommendations (no classifier changes made)
1. **Keep Pro size limits relative to Syn.** They are on solid ground. Consider loosening `pro_min_size_below_syn` (0.1 → ~0) or making it depend on time of day, because afternoon Pro come within 0.1 of Syn.
2. **Add a per-file Pro-headroom QC value:** Pro median SSC minus the SSC trigger (log10), or the estimated fraction lost below it. Show it in the review and console. Flag Pro size/volume where it is under 0.4 log or loss is over 2%. The code is in `pro_scatter_plots.m` (`lost`).
3. **Fix the compactness tests:** where a component sits within ~0.3 log of either trigger, judge `pro_max_sd_BL3` and `pro_max_sd_size` from the untruncated side (upper half-SD), as `lost` does. This targets the knife-edge seed flips directly.
4. **Express the SSC trigger in bead units in `info`.** Rules or reviews can then see when a size limit falls below the trigger.
5. **Don't use FSC for Pro.** Do not add GL1 below 0.5x bead.
6. **For a future Pro run setting** (revised after the voltage check):
   - Don't lower the 220 V trigger to 100. That trigger sits at the no-pulse noise ceiling, and on AR78/AR79 it let in a background that is 38% short-pulse events.
   - Raise SSC to 260 V with a trigger of ~400–600 raw instead. That is 4–6x above the noise ceiling, which does not scale with voltage. In particle terms it is ~100–150 raw at 220 V, so it removes the summer and dawn truncation without admitting noise.
   - The preserved 260 V / 900 runs already show this works.
   - Check the 1 µm bead and large-cell scatter for saturation at 260 V (SSC compresses above ~10^5.6 there). The size merge onto GL1 covers large cells.
7. **Inspect EN627 C17N08** (preserved Feb 2019 samples, run Mar 2025): its "Pro" scatter sits on the trigger.

8. **Zero widths on AR92 and AR95: checked, no effect now.** Script: `split_pair_check.m`; one row per file in `split_pair_check.csv`. It replicates the split-pair step of `assign_class_v2` with and without the width limits, over 160 live hold-out files: all 30 of AR92, AR95 and EN661, and 5 from each other cruise.
   - **Where the widths are missing:**
     - AR92 Sample and Pro runs: SSC-W and BL3-W are 0 for 56–98% of events (20 of 30 files). AR92 Euk runs have normal widths.
     - AR95: Pro runs 39–88% zero, Sample runs 19–26%, Euk runs under 1%.
     - Partly zero elsewhere too: EN661, EN668 and AR61B have 23–65% zero SSC-W.
   - **Split pairs:** at most 1 per file on AR92, 0 on AR95, against the 20 needed to merge. The merge and the unpaired-part flags (6–9) never switch on for these cruises.
     - Only EN661 05Feb(19) (1,178 pairs) and 05Feb(20) (445) merge, as intended.
     - The pair count does not depend on the width limits (identical with and without them in 159 of 160 files).
   - **The 20-pair guard is what protects these cruises.** If a file did merge, the unpaired green-part test would lose its width limits:
     - zero-width AR92 files have 20–312 green-spectrum events per file, and almost all would pass;
     - in AR92 Euk runs with real widths, the limits cut 84–656 such events to 1–2.
   - Keep the guard, or require measured widths before using the width limits.
9. **Missing widths: area and height are fine; width is only partly recoverable.** Scripts: `width_ah_files.m`, `width_by_height.m`, `width_from_h_ah.m`.
   - **A/H is normal in the zero-width files.** At each height, median log10(A/H) matches the files with widths to within ~0.01 (e.g. SSC at 10^3–10^3.5: -0.024 in AR92 Pro(7), -0.024 in AR92 Euk(10), -0.022 in AE2426). A/H sits near 0 (±0.03) below 10^4 and rises to +0.1–0.16 for the brightest pulses, the same in both kinds of file. So the area and height columns are unaffected.
   - **Width is recorded only for bright pulses.**
     - In AR92 Pro(7) and AR95 Pro(16), SSC-W and BL3-W are 0 for every pulse below 10^3.5 raw.
     - Between 10^3.5 and 10^4, 24–72% of pulses have a width; above that, all do. Those widths are 3–6x shorter than normal: SSC-W 25 against 92–169 at 10^4–10^4.5.
     - In normal files, every pulse has a width, and it grows steadily with height (36 at 10^2.5 to ~370 at 10^5.5).
     - That fits width measured as time above a fixed level, with the level set roughly 10x higher in those runs (confirmed in item 10: a wrong pulse-width threshold in those AR92/AR95 runs). It is not a loss of signal.
   - **Inferring width:**
     - In files with widths, log W is explained mostly by log H (R² 0.58–0.89). A/H alone gives 0.27–0.45; H and A/H together give 0.71–0.95.
     - A fit on AE2426 applied to other files predicts log W with RMSE 0.05–0.16 (12–45%). The bias is up to +0.08 (SSC) and +0.12 (BL3) on AR95.
     - So width can be approximated, but almost all of its information is already in H and A/H.
   - **Recommendation:** where W is missing, use A/H (as the classifier already does with BL3_AH), or treat W as missing. Don't impute W. The W-based limits in the split-Syn test would be better expressed in A/H for any cruise whose widths are unreliable.
10. **The missing widths come from `#WIDTHTHRESHOLD` in the FCS header.** Script: `fcstext.py` reads the FCS TEXT segment; `fca_readfcs` does not return this keyword. Table: `width_threshold_check.csv`, the 160 split-check files.
    - AR92 Pro(7) has `#WIDTHTHRESHOLD = 5100`; AR92 Euk(10) has 100. 5,100 raw ≈ 10^3.7, exactly where widths start appearing in item 9.
    - Across the 160 files:
      - every file at 5100 has largely zero widths: 20 AR92 Sample/Pro files with SSC-W zero 57–98%, and 19 AR95 Pro/Sample files with 19–88%;
      - every AR92 and AR95 file at 100 has normal widths (SSC-W zero 0–3%).
    - So width is time above `#WIDTHTHRESHOLD` (raw, the same for all channels). At 5100, pulses below ~5,000 raw get W = 0, and brighter ones get only the time above 5,100.
    - **This was a setting error** (confirmed by the user, 7 Dec 2026). The pulse-width threshold should have been 0.1 (header 100), as on every other cruise since AR31A. It was set to 5.1 in the AR92 and AR95 Sample and Pro run templates by mistake, and nobody noticed until now. Widths in those runs are not usable. Pulse heights and areas are unaffected (item 9).
    - **Full header scan (all cruises, 176k files):** the error runs from AR92 to AR98A (Aug – Nov 2025). AR92: Pro and nearly all Sample runs. AR95: Pro runs, the 22–23 Oct Sample runs and 90 Euk runs of 21 Oct. AR96: Pro runs. AR98A: Pro runs and 276 of 803 Sample runs. AR99 onward is back at 100; EN608–EN617 were at 1000. The split-pair check (item 8) covered only AR92/AR95. Per-file table: `width_threshold_all_files.csv`.
    - **Split-pair check on AR96 and AR98A (8 Dec 2026):** every 4th file at 5100 and every 8th at 100 (1,549 files; `split_pair_check2.m`, `split_pair_check_ar96_ar98a.csv`). Pair counts are identical with and without the width limits in every file, so the zero widths change no merge decision. AR96 has at most 1 pair.
    - **But AR98A has a green-laser signal loss on 7 Nov 2025, 00:35–02:43 UTC** (6Nov2025_alt_Pro(13) Sample(77)–(114), 35 files; `ar98a_scan.m` over all 5,549 November files). Syn-like events with blue-excited PE (BL2) but no green-excited PE (GL2) reach 6–187% of normal Syn, against ~0 in the rest of the cruise, including other 5100 files. So it is an episode, not the width threshold.
      - Only 3 files reach the 20-pair merge limit: Sample(92) 22, (95) 20 and (103) 26.
      - Even there, pairs are a tiny share of the blue-only events (26 of 4,677). Most blue-only Syn have no green partner, so this looks like the green signal missing, not an EN661-style delay split, and the merge step does not fit it.
      - **How `assign_class_v2` classes them** (`ar98a_dropout_classes.m` and `.csv`, Sample(70)–(121)):
        - Over Sample(77)–(114) there are 50,698 blue-only events, against a baseline of ~40 per file.
        - Syn drop from about 18,000 per file to as low as 12,400. Syn plus blue-only stays near the baseline, so the blue-only events are Syn that lost their green-laser PE.
        - **In the 35 files below the 20-pair limit,** most blue-only Syn go to class 1 (Euk without PE): 64–86% of them in Sample(90) and (96). About 3.5% go to Pro and the rest to unassigned. Euk (class 1) counts rise up to 93% above the ~4,500 baseline, with 12 files more than 25% high.
        - **In the 3 merged files** (Sample(92), (95) and (103)), the blue-only events are flagged as unpaired blue parts and left unassigned (2,591, 3,167 and 4,651). So Syn are 15–27% low there but Euk are not inflated.
        - Either way, Syn are undercounted for about 2 h, and in most files the loss turns into false Euk.
        - **Fixed in step 27** (`fef3b94`, 8 Dec 2026; `cfg.sig.greenloss`): in files where the detector fires, blue-only Syn are counted as Syn (Syn type 9). AR98A Syn are back to 16.8–20.1k per file and Euk to 4.1–5.6k. The same check found a second episode on AR104 (23–24 Oct 2026). AR98A and AR104 need reclassifying through `process_cruise` to pick it up.
    - **Not explained by this:** EN661, EN668 and AR61B have threshold 100, yet 11–70% zero SSC-W and BL3-W. These are the 2021 cruises with laser-delay and flow problems (EN661 is the split-Syn episode). That is a different cause, not followed up here.

## Bacteria scatter in SYBR runs (added 7 Dec 2026)
Question: is bacteria SSC real or noise? Short answer: **real**. Bacteria sit far above both the noise floor and the SSC trigger. The SYBR (BL1) trigger, not SSC, sets the dim edge of the cloud.

Data: 104 preserved SYBR (hbac) runs, 4 per cruise, from the discrete hold-out list (SG2105 through 2026). Each was classified with `assign_class_hbac`; bacteria are class 9, LNA/HNA come from `info.bact_type`. Scripts: `classifier_dev/bac_scatter_file.m`, `bac_scatter_survey.m` and `bac_scatter_plots.m`. Output: `output/bac_scatter_survey.mat`, plus `bac_scatter_representative.png`, `bac_scatter_survey.png` and `bac_scatter_files.csv` in `output/pro_scatter/`.

Findings:
- **One setting throughout:** all 104 runs were at SSC 260 V with trigger AND_SSC 100 / AND_BL1 200 and `#WIDTHTHRESHOLD` 100. The SSC trigger sits at -3.33 in 1 µm bead units, about 1 log below the Pro-run triggers. No bacteria event had zero SSC width, including on EN668 and AR61B.
- **Far above the noise floor:**
  - Median bacteria SSC is about 1,960 raw (1,590–2,730 across runs), 1.20–1.49 log above the 100 raw trigger.
  - The 10th percentile is at least 218 raw (median 680).
  - The no-pulse floor is ≤100 raw at 260 V (it reads exactly 0), so even the dim tail is mostly above it.
- **No SSC truncation:** the estimated share of bacteria below the SSC trigger is under 0.01% in every run. In the event plots the cloud's left edge is the BL1 trigger at 200 raw. Any loss of dim bacteria comes from SYBR, not SSC.
- **Spread is mostly real, after allowing for low-signal noise:** bacteria SSC robust SD is 0.30–0.31 log (LNA 0.22, HNA 0.35). The beads are 4–100 times brighter than bacteria, so their 0.02–0.06 spread alone is not a fair comparison. Noise was checked two ways:
  - *Electronic noise*, from the bead HV sweep (bead_hv_experiment2, SSC 150–270 V, so the photon count is fixed; `bead_ssc_spread_vs_hv.m` in this folder). The 1 µm bead's SSC spread is 0.03–0.05 from 250,000 down to about 4,000 raw and only 0.046–0.056 at 2,800–4,000 raw. That implies additive noise of about 100–200 raw (SD): about 0.03 log at the bacteria median and 0.09 log at the run 10th percentile (about 700 raw).
  - *Photon noise*, bounded by the 0.5 µm bead. Its whole SSC spread (0.034–0.045 at 7,800 raw at 220 V; about 32,000 raw at 260 V) is taken as photon noise and scaled to the bacteria's photon count (∝ raw SSC at fixed HV). This is an upper bound, since the beads' own size variation is counted as noise.
  - A simulation (lognormal bacteria plus this noise, SSC trigger 100; `bac_spread_noise.m` in this folder) gives noise-corrected spreads:

    | noise model | noise alone at the median | at the run 10th percentile | corrected spread | real share of variance |
    |---|---|---|---|---|
    | electronic only (150 raw) | 0.03 | 0.09 | 0.30 (0.24–0.37) | ~100% |
    | + photon bound, 150 raw | 0.14 | 0.24 | 0.27 (0.21–0.34) | 80% |
    | + worst photon bound, 250 raw | 0.19 | 0.33 | 0.25 (0.18–0.33) | 70% |

  - So at least 70% of the variance is real, at least 0.25 log of spread. The dim tail is a different matter: at a few hundred raw, single-event SSC could carry 0.25–0.35 log of noise in the worst case. Per-event sizes of the dimmest bacteria are imprecise even though the population median is not. HNA's larger spread (lower SSC) may partly be this noise.
- **Plausible size:**
  - Median size is -2.02 (5th–95th percentile across runs -2.08 to -1.93), about 1.2 log below the 0.5 µm bead.
  - For cells (relative refractive index about 1.04, against 1.19 for polystyrene in water), that is roughly 0.5 µm.
  - Bacteria are a little smaller at depth: -2.04 at ≥60 m against -2.00 at ≤20 m.
  - The median barely varies between runs, unlike Pro (diel cycle).
- **Correlation is not evidence either way:**
  - Within LNA and HNA, ρ(SSC, SYBR) is about 0.45, inside the 0.42–0.71 that identical 1 µm beads give from illumination alone (SYBR-run lab bead files, BL1 channel).
  - The LNA/HNA cut is also slanted in SSC vs SYBR (`hbac_hna_split`), which shapes within-group ρ.
  - Pooled bacteria ρ is 0.10 because LNA and HNA differ in SYBR but overlap in SSC.
  - FSC carries nothing at this size (ρ(SSC, FSC) 0.04).
- **Pro in SYBR runs is not a size reference:** where there are ≥100 Pro, they sit 0.4–1.1 log above bacteria (14 runs). The small Pro class in SYBR runs probably includes other particles.

What this means:
- Bacteria SSC, and so bacteria size from SSC, is usable at the SYBR settings.
- The SSC trigger (100 at 260 V) has about 20 times headroom on the bacteria median and loses none of them.
- The SYBR trigger is the one to watch for dim LNA.
- No change to the hbac rules is suggested by this.
