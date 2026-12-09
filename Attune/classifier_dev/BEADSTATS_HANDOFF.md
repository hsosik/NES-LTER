# Bead stats: review and simplification (handoff)

Starting point for reviewing and simplifying how bead statistics are computed and saved. It was written from the classifier redesign work in `classifier_dev/` (Nov 2026).

## Current pipeline

- **[process_beads_PT_adjust_3.m](../process_beads_PT_adjust_3.m)** is called from the processing wrapper with `(basepath, FCSfileinfo, beadfiles2include, beadtype, OD2setting)`.
  - It picks bead files by name match, clusters the 0.5, 1 and 6 µm FCB beads (classes 1, 2, 3), and sets a QC flag.
  - It writes `<cruise>/bead_calibrated/beadstat_2026.mat`. That file holds the variables `beadstat_2026`, `notes`, `beadtype`, `bead_ch_names` and `beadfiles2include`.
  - It writes figures to `bead_calibrated/bead_plots_2026/`.
  - There is a separate PT-bead branch with 2.4 and 3.2 µm beads.
  - The SSC-A/GL1-A 1 µm ratio (`mean1micron_SSCA2GL1A`) is also computed, for the OD2 size merge.
- **Uncommitted local edit, keep it:** the `mode1micron_SSCA2GL1A` line (around line 490) is commented out.
- An older generation, `beadstat_2021`, may still be read elsewhere (`process_wrapper_*`, the `generate_attune_table` path). Check before renaming anything.

## What the classifier prototype reads

The new classifier reads the bead table only through `classifier_dev/bead_reference.m`. A simplified table must still provide, or `bead_reference` must be adapted to:

| Field | Use |
|---|---|
| `time` | bead runs within ±`cfg.bead_window_days` (1.5 d) of the sample; nearest run if none |
| `QC_flag` | logical; only flagged-good runs are used |
| `median1`, `median2`, `median3` | median peak **height** of the 0.5, 1 and 6 µm populations, indexed by channel name `'<ch>-H'`, for FSC, SSC, GL1, BL1, BL2, BL3, GL2, GL3, GL4 |
| `hv` | detector voltage per channel for each run |
| `parname` | channel names that line up with the `hv` columns (`parname(row, 2:end)`) |

- **Which bead each channel uses** (`cfg.bead_pop`):
  - 0.5 µm: BL2, GL2, GL3, GL4 (GL3 was 6 µm until Dec 2026; see "GL3 on the 0.5 µm bead" below)
  - 1 µm: FSC, SSC, GL1, BL1, BL3
- `attune_features.m` brings the bead position to each sample's voltage, with signal proportional to hv^k (`cfg.k`: 8.5, or 7.1 for SSC).
- Areas, means, counts, the 2.4/3.2 µm PT beads and the OD2 ratio columns are not used by the classifier.

## Findings from the classifier work

These are relevant to what is worth keeping.

- **Voltage scaling.**
  - Detector response follows a power law, signal ∝ hv^8.5, fitted across 332 QC'd bead runs from 39 cruises (`collect_bead_runs.m`, `fit_gain_curves.m`).
  - Syn in samples alternating between Pro and standard settings gives the same exponent (8.4 ± 0.6).
  - Correcting to a reference voltage removes the settings offset (`analyze_normalization.m`).
- **Scatter becomes cruise-independent once bead-relative.**
  - Between-cruise SD of the Syn position: SSC 0.39 → 0.07, GL1 0.74 → 0.06.
  - Fluorescence brightness does not become cruise-independent: the remaining spread is biological, tied to temperature.
- **0.5 vs 1 µm on SSC.**
  - Both peaks are equally repeatable, with run-to-run SD 0.005 log10 within a cruise.
  - They sit a constant 0.84 ± 0.01 log10 apart across 20 cruises.
  - The classifier uses the 1 µm bead.
- **GL1 vs SSC.** SSC and GL1 (OD2 scatter), each on its own 1 µm bead scale, are treated as equivalent for the size merge, as in `batch_mergedSSC2volume`. In the linear range they differ by −0.02 to −0.11.
- **OD2 placement.** The GL1 size merge assumes OD2 is on GL1. Cruises with OD2 on SSC, or with no OD2, need that recorded per cruise; `OD2setting` already exists as an input.
- **Classifier README.** Details are in `classifier_dev/README.md`, sections "Test 1" and "SSC bead reference".

## Possible simplification directions (to discuss)

- One tidy table per cruise: one row per bead run per population per channel, holding time, file, population, channel, peak height median, robust SD, n, hv and QC. The wide `median1/2/3` cell layout would go.
- Keep only what downstream code reads, so the clustering diagnostics live in the plots rather than the table.
- Store the voltage exponent and the reference voltage with the table, or keep them only in config.
- A single bead-reference function shared by the classifier and the existing processing chain.
- Decide whether the PT-bead branch is still needed.

## Constraints

- **Classifier contract:** the classifier prototype must keep working. Rerun `classifier_dev` scoring (`score_agreement` on 15 files each from AR92, AR95, EN727 and HRS2609) after any change to the table.
- **Branch and uncommitted edits:** the work is on branch `classifier-redesign`. Other uncommitted edits belong to the user and must be left alone: `Discrete_Samples/*`, `assign_class_summer.m`, `attune_lter_moviemaker.m`, `process_wrapper_2024b.m`, and the IFCB files.
- **Commits:** don't commit unless the user asks.
- **Data paths:** data is under `\\sosiknas1\lab_data\Attune\cruise_data\<cruise>\bead_calibrated\`. In bash heredocs, write the UNC path as `['\' '\sosiknas1...']`.

## Implemented (Nov 2026)

`process_beads_PT_adjust_3.m` was rewritten. It now writes `bead_calibrated/beadstat.mat` (variables `beadstat`, `meta`) and plots in `bead_calibrated/beadstat_plots/`. The old `beadstat_2026.mat` and `beadstat_2021.mat` files are left in place but nothing reads them any more. Read the new file with `load_beadstat(bp)`.

- **Table:** one row per bead run: `filename`, `time`, `hv` (table by physical channel), and per population P = 05, 1, 6: `nP`, `QCP` (true = good), `whyP`, `peakP` (KDE mode, linear), `medP` (median, linear), `rsdP` (robust SD of log10). Channels are physical channels named in the current filter layout (`FSC_H` … `GL4_H`, `SSC_A`, `GL1_A`).
- **Code (classifier_dev):** `attune_config` (OD2, filter layout and FCB-bead availability per cruise, from the configuration history sheet), `bead_signature` (reference bead positions, gating channels, QC limits; k from `classifier_config`), `find_beads` (gating and QC), `bead_peak` (KDE mode), `measure_beads` (two passes per cruise and the table), `plot_bead_gates`, `generate_beadstats` (batch over all or listed cruises).
- **Consumers updated:** `bead_reference.m` (QC and peak per population), `batch_mergedSSC2volume.m` (1 µm peak, QC'd runs only), `collect_bead_runs.m`, `extract_cluster_centers.m`, and 27 dev scripts (`load_beadstat`).
- **Regenerated:** 42 cruises, 762 runs. QC good: 0.5 µm 736, 1 µm 752, 6 µm 677. EN608 to EN627 have no FCB bead runs.
- **Classifier check** (`score_agreement`, 15 files each; `output/beads_baseline` vs `output/beads_new`): mean agreement AR92 0.9833 → 0.9833, AR95 0.9513 → 0.9490, EN727 0.9226 → 0.9216, HRS2609 0.9778 → 0.9774. The bead references move by ≤ 0.011 log, the largest being GL1, where the median sat low. One AR95 AltPro file drops 0.961 → 0.905 because 800 events are added instead of 218.
- **Design and test scripts:** in `bead_design/` (`run_bead_prototype`, `compare_bead_prototype`, `plot_bead_disagreements`; outputs in `output/bead_proto*`). The pipeline does not need them.

## Cruises with only PT beads (Nov 2026)

**Superseded (Nov 2026):** the installed tables for all six early cruises (EN608, AR28B, AR29, EN617, AR31A, EN627) now come from `pt_transfer/make_perf_beadstat.m`. It uses the performance tests themselves, with `meta.source = "PT performance test transfer"` (see `pt_transfer/README.md`). Checked 9 Dec 2026:

- They carry 0.5 µm GL3 peaks.
- Recomputing their FCB−PT offsets from the current FCB tables (rebuilt 22–23 Nov) changes them by ≤ 0.0015 log.
- All the early cruises and the 2019 calibration cruises use PT lot `1D74`.
- Repeat tests within a session differ by ≤ 0.02 log on BL3, so the session-last rule makes no practical difference.

The PT-bead conversion described below (`generate_pt_beadstats.m` with `find_pt_beads.m`, `meta.source = "PT conversion"`, EN617, AR31A and EN627 only) is kept for reference and is no longer installed.

- **PT beads:** one size, three intensity levels (~1.4 log apart) per fluorescence channel, repeatable to about 0.02 log. The PT runs are in `cruise_data/beads/PT_beads_seawater_settings` and `PT_beads_bead_settings`.
- **Conversion:** FCB peak = PT level + (FCB − PT) offset. The ratio of two beads on one detector does not depend on gain or laser power, so the offset carries over between dates with the same filters.
- **Calibration:** FCB runs of 20 Mar – 12 Apr 2019 against PT runs of 28 Feb – 5 Mar 2019, at identical voltages.
- **Cross-check:** PT runs at bead settings on the same days as the FCB runs (scaled with k) give offsets within 0.01–0.02 log (fluorescence) and 0.015–0.03 (FSC, SSC), with run-to-run SD 0.005–0.027.
- **AR31A:** only bead-settings PT runs exist. They are brought to seawater settings with the July 2018 same-day bead→seawater offsets (pair SD ≤ 0.03). Its 25–26 Oct PT runs show no PT levels on the green channels (laser or delay off?), so GL2–GL4 are NaN. A 16 Nov 2018 run looks normal but falls outside the cruise window.
- **EN627:** the PT scatter (FSC, SSC) moves between runs by up to ~0.5 log, which looks like a real change in instrument state (cleaning). The synthetic FSC and SSC therefore vary too (SD 0.19, 0.09); fluorescence varies 0.02–0.06.
- **GL1:** no green scatter channel before Aug 2019, so there is no GL1 reference. `bead_reference` now warns and returns NaN for a channel without QC'd runs.
- **Outputs:** calibration and per-cruise tables in `output/pt_conversion.mat`.

## Between-cruise bead checks (Nov 2026)

The between-cruise (lab) bead checks have one table: `between_cruises\outputs\lab_beadstat.mat`, from `classifier_dev\discrete\lab_beadstat` (same method as the cruise tables), which `preserved_bead_step` reads for preserved samples. A first version of this analysis wrote a separate table with `generate_between_beadstats.m` (`between_cruises\beadstat_2026\`). It duplicated `lab_beadstat.mat` and was deleted in Dec 2026; the script is in git history (commit ddbc499). The findings below came from it. The old `between_cruises\outputs\beadstat.mat` (2021 format, still read by `Process_Preserved_AllSteps*`) is untouched.

- **QC good (deleted table, 297 runs from 2019–2026 not in any cruise table):** 0.5 µm 284, 1 µm 269, 6 µm 229. Most failures are 6 µm runs in 2022–2023 with too few or no 6 µm beads.
- **Fresh FCB working stock (11 Dec 2024):** a new working dilution of the same manufacturer bead lots, not a new bead lot. FCB-only shifts over one week, runs of 3–6 Dec (5) against 11–17 Dec (10), new − old in log10:

  | Bead | Channel | Shift |
  |---|---|---|
  | 0.5 µm | BL2 | +0.06 |
  | 0.5 µm | GL2 | +0.06 |
  | 0.5 µm | GL4 | +0.02 |
  | 1 µm | FSC | −0.01 |
  | 1 µm | SSC | −0.02 |
  | 1 µm | GL1 | −0.02 |
  | 1 µm | BL1 | −0.05 |
  | 1 µm | BL3 | −0.08 |
  | 6 µm | GL3 | +0.02 |

  Against the performance tests, only the small 0.5 µm BL2/GL2 step (+0.05–0.06) lines up with the new stock. The 1 µm BL3/BL1 values recover within weeks, so they look like run-to-run variation, which is larger in the first week (SD 0.02–0.04 on fluorescence). See "Fall 2024: the PT reading moved, not the FCB beads" below.

## GL3 on the 0.5 µm bead (Dec 2026)

`cfg.bead_pop.GL3` is now the 0.5 µm bead (it was 6 µm), plus `cfg.bead_offset.GL3 = 0.138`. `bead_reference` adds the offset, which keeps normalized GL3 on the former 6 µm scale on average, so no threshold needed re-tuning.

- **Why:** GL3 enters only the spectral ratios GL2:GL3 and BL2:GL3, whose other channel is already on the 0.5 µm bead. With 6 µm for GL3, every ratio carried the 6-to-0.5 µm GL3 bead difference, which ranges 0.07–0.22 log10 between cruises (SD 0.037). It is about 0.20–0.22 in 2019, 0.19–0.20 on EN715/EN720 and 0.07 on HRS2601.
- **Over 43 FCB cruises:**

  | | 0.5 µm | 6 µm |
  |---|---|---|
  | Runs passing QC (of 769) | 743 | 683 |
  | Within-cruise SD of GL3 peak | 0.004 | 0.010 |
  | Sample files on a fallback run | 7% | 9% (AR79: 86%) |
  | Bead term of GL2:GL3, SD between cruises | 0.016 | 0.035 |
  | Bead term of BL2:GL3, SD between cruises | 0.10 | 0.13 |

- **Syn:** cruise medians of Syn bead-normalized GL2:GL3 (24 cruises, simple Syn gate) have a between-cruise SD of 0.028, against 0.035 with 6 µm. They also group clearly by season: summer 0.14–0.20, other seasons 0.18–0.24.

  ![GL3 bead difference (6 − 0.5 µm) by cruise, and Syn GL2:GL3 cruise medians with each bead](reports/beadstats/gl3_bead.png)
- **Classification:** with the same 15 files from each of AR92, AR95, EN727, HRS2609, EN720 and HRS2601, the GL3 reference moves −0.063 to +0.058 log10. Only 72 of 1.5 million phytoplankton events change class, at most 0.4% in one file, and agreement with the old class files is unchanged to the fourth decimal (`bead_design/compare_gl3_bead.m`, `output/compare_gl3_bead.mat`). Most classifier tests compare GL2:GL3 with the file's own Syn, so the switch mainly makes absolute bead-normalized spectra comparable between cruises.
- **Bead review page:** draws its reference line without the offset, so it lines up with the 0.5 µm runs.

## Full performance-test record (Dec 2026)

`service_PT_logs` holds 881 tests with a `Results.xml` (898 PT and 54 baseline folders), Jan 2018 – Nov 2026. `bead_design/parse_pt_results.py` parses them into `output/pt_logs/pt_results.csv`, and `bead_design/pt_log_checks.m` writes `output/pt_logs/pt_log_checks.mat` and `.png`. Tests are grouped into sessions (gaps < 4 h) and only the last test of each session is used, preferring one that passed. Each of 846 FCB bead runs (cruise and lab) is paired with the nearest session-last test within 1 day:

`offset = log10 FCB peak − (log10 PT MFI + k log10(hv_run / PMTV))`

- **PT bead lots:** four. `1D74` covers Jan 2018 – Jul 2019, i.e. every early cruise and the 2019 calibration pairs; then `08AB` (Aug 2019 – Jan 2024), `2975` (Sep 2022 – Jul 2024, used alongside `08AB`) and `7653` (Jul 2024 on).
- **Offsets are tight within a lot and optical state:** robust SD 0.005–0.025 log10. They step between PT lots by up to ~0.06 on fluorescence, so a transfer must use offsets from the same PT lot; for the early cruises it does.
  ![FCB − PT offset per channel, 2019–2026, by PT bead lot](reports/beadstats/offsets_timeline.png)

  Each point is one FCB bead run paired with the nearest session-last performance test, minus the channel's median since Aug 2019. A flat series means both beads track the instrument alike. A shift within one PT lot means one bead, or how the instrument sees one bead relative to the other, changed. Fall 2024 (below) is such a shift, on the PT side.
- **SSC is size-dependent over time:** the 1 µm FCB/PT SSC offset drifts about +0.1 log10 from 2020 to 2026 (−0.92 → −0.80) across lots, while 6 µm/PT stays flat (+0.09). This is a slow, size-dependent change in scatter, of the kind the Mie work models.
- **Scatter state of the early cruises:** the scatter index is SSC sensitivity relative to BL1–3 from the PT voltages, compared within an OD2 state. The OD2-on-SSC cruises EN608, AR28B, AR29, EN617 and AR31A sit within ±0.05 of the TN368 calibration state, so their SSC transfer holds. EN627 (no OD2) sits about 0.6 below the AR34B/RB1904 calibration state, which confirms that its SSC transfer is unreliable.

  ![Scatter index per performance test, 2018–2019, by OD2 state](reports/beadstats/scatter_state.png)
- **Fall 2024: the PT reading moved, not the FCB beads.** Within PT lot `7653`, from Jul–Sep 2024 to Jan–Apr 2025 the FCB − PT offset falls on BL3 (−0.18), GL4 (−0.11), GL3 (−0.08), GL2 (−0.06) and BL1 (−0.03). Each offset is the FCB bead alone (voltage-normalized) minus the PT sensitivity, so the two parts can be separated on the same pairs. The FCB beads rise by a similar amount on every channel (+0.05–0.09; BL2 +0.15), which looks like a common instrument change. The PT reading rises more, and unevenly by channel (BL3 +0.24, GL4 +0.17, BL1 +0.11). The PT shift builds gradually from Sep 2024, and PT tests in fall 2024 alternate between two voltage levels (e.g. BL3 366 and 377 V). It settles at the 11 Feb 2025 baseline and software update (5.3 → 6.2), where the FCB beads also step up about +0.07 on BL3 and BL1. No baseline or service is logged between Jul 2024 and Feb 2025. Over 2022 – mid-2024 against 2025–26, FCB BL3 alone is flat (−0.006) while the PT BL3 reading rises by 0.15. The FCB beads (same manufacturer lots throughout; 11 Dec 2024 was only a fresh working stock) are therefore the steadier reference, and `bead_reference`, which uses only FCB beads, needs no correction for this. For PT transfers, use offsets from the same PT lot and, where possible, close in time. An earlier draft of this note blamed a "new bead mix"; that was wrong.

  ![FCB bead alone, PT sensitivity and FCB − PT offset, Jul 2024 – Apr 2025](reports/beadstats/fall2024_pt_shift.png)
