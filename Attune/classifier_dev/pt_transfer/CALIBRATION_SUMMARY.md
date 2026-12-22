# Attune side scatter → cell volume: calibration summary (Nov 2026)

How volumes are now computed for every NES-LTER Attune cruise, why, and how sure we are.
Details and intermediate checks are in [README.md](README.md). Figures are in
`classifier_dev/output/pt_transfer/`.

## 1. Configurations at a glance

| Period | Cruises | Scatter channels | Bead reference | Volume calibration |
|---|---|---|---|---|
| Jan 2018 – Jan 2019, Jul 2019 | EN608, AR28B, AR29, EN617, AR31A, TN368 | SSC 488 nm with OD2 (one channel) | TN368: FCB beads. Others: PT performance tests transferred to FCB units | 488 nm, linear: `log10 V = 1.4066·log10(SSC/bead) + 1.2109` |
| Feb – May 2019 | EN627, AR34B, RB1904 | SSC 488 nm without OD2 (160–200 V) | AR34B, RB1904: FCB. EN627: PT conversion | same 488 nm line, **after decompressing** large-particle SSC. EN627 SSC flagged (degraded optics) |
| Aug 2019 → | EN644 … AR104 | SSC 488 nm (small cells) + GL1 532 nm with OD2 (large cells), merged in bead units | FCB beads | `log10 V = 1.1979·log10(merged/bead) + 1.0830` |

Everything is in **1 µm FCB bead units**: each channel is divided by that day's 1 µm bead peak on
the same channel, at the sample's voltage (signal ∝ hv^8.5).

## 2. Instrument effects that shaped the calibration

**Low-signal excess with OD2.** Below ~100 raw counts, scatter through the OD2 filter reads
too high, and the excess grows as the signal falls:

| Raw signal (counts) | Excess (log10) |
|---|---|
| 10^2.0 | +0.04 to +0.09 |
| 10^1.8 | +0.15 to +0.22 |
| 10^1.6 | up to +0.95 |

Seen on GL1 in 15 field cruises, and directly on SSC in the 2019 Syn culture. Syn sits right at
this knee. In the current layout Syn is therefore sized on SSC, and the merge to GL1 starts only
at 0.5× bead.

![GL1 vs SSC](../output/pt_transfer/gl1_lowsignal.png)

**Compression of SSC without OD2.** Large particles read too low on SSC-H without OD2, and more
so at lower voltage. From the same cultures run with and without OD2 (2019), in bead units:

- Linear below ~3× bead, rolling off to almost flat above ~12× bead.
- A smooth fit has rmse 0.057 log.
- The knee moves with SSC voltage (from the bead voltage sweeps): ≈ 1.00 log at 160 V,
  1.09 at 200 V, 1.085 at 220 V.
- A 6 µm bead at 220 V (2020) falls on the curve within 0.04.

![compression](../output/pt_transfer/ssc_compression.png)

**Consequence for the merge window.** The SSC→GL1 switch is now set in bead units
(**0.5–2× the 1 µm bead on GL1**), not raw counts. Both channels are linear there at the old
settings (SSC/GL1 220/220 V) and at the new ones (AR104: 240/180 V). The old 500–1000 count
window was 0.45–0.9× bead at 220 V but 2.6–5.2× bead on AR104, where SSC is already compressed.

## 3. Current-layout calibration (Aug 2019 → )

- **Cultures:** 12 cultures from July/Aug 2026 (one row per culture, as in
  `size_calibration_fit_jul2026.m`; T. weissflogii kept, because field samples contain diatoms).
- **Attune modes:** taken in log space (KDE peak of log10 signal). The earlier linear-bin
  histogram modes read 0.03–0.19 log low for broad populations.
- **Coulter modes:** per log diameter (`compile_cc_histograms.m` now uses count × diameter).
- **Result:** `log10 V = 1.1979·log10(merged) + 1.0830`; 95% CI slope 1.01–1.39, intercept
  0.88–1.29; rmse 0.26 log (r² 0.95). Now in `Attune_SC2vol('SSC-H')`.
- **21 Dec 2026 refit:** the 1 µm bead normalization now also uses log-space modes
  (`compile_attune_histograms.m` → `AttuneSummary_saved_19Dec2026.mat`, `AttuneMode`; old
  linear-bin modes kept as `AttuneModeLinear`). The 14 Nov fit (1.1962x + 1.0826) moves by
  −0.001 to +0.004 log V for x = −1 to 2.
- **Change from the 11 Sep 2026 fit** (1.1696x + 1.1592): about 0.08 log (17%) lower volume for
  small cells, nearly unchanged for large ones.

![2026 calibration](../output/pt_transfer/vol_cal_SSC-H_merge_14Nov2026.png)

Modes, linear-bin vs log space:

![attune modes](../output/pt_transfer/modes_attune_2026.png)
![coulter modes](../output/pt_transfer/modes_coulter_2026.png)

## 4. Pre-Aug 2019 calibration

- **One 488 nm calibration.** The 12 cultures of March/April 2019 run with OD2 on SSC (linear)
  give `log10 V = 1.4066·log10(SSC/bead) + 1.2109`; 95% CI slope 1.23–1.59; rmse 0.23 log. All
  modes in log space.
  - Where SSC without OD2 is still linear, bead-normalized SSC with and without OD2 agree within
    0.02 log. So this one line applies to both groups of cruises.
- **No-OD2 cruises** (AR34B, RB1904 at 160 V; EN627 at 200 V): SSC is decompressed first
  (`ssc_decompress`), then the same line is applied.
  - Beyond the invertible range (~7× bead at 160 V, ≈ 460 µm³; ~9× at 200 V, ≈ 620 µm³), the
    volume is set to that limit (a lower bound) and `vol_flag` is true.
  - `generate_attune_table` counts flagged cells as > 10 µm (out of the ≤ 10 µm bins, still in
    ≤ 20 µm); their biovolume stays at the lower bound, so large-cell biovolume is underestimated.
- **Bead references for EN608, AR28B, AR29, EN617, AR31A** come from the Attune performance tests.
  - Validated against paired FCB runs: residual RSD 0.005–0.012 log.
  - Installed as `beadstat.mat`; the old PT conversions for EN617 and AR31A are kept as
    `beadstat_PTconversion.mat`.
  - With these, Syn SSC on all OD2-on-SSC cruises agrees with TN368 (real FCB beads).

![2019 calibrations](../output/pt_transfer/final_cal_2019.png)
![bead transfer validation](../output/pt_transfer/validation_residuals.png)

## 5. Why the 488 nm and 532 nm calibrations differ

For large cells the 2019 (488 nm) line is steeper than the 2026 merged line (large cells end at
532 nm on GL1). OD2 does not cause this: it is neutral at both wavelengths. A Mie model
(`classifier_dev/mie_scatter/`) shows the cause is **pigment absorption**:

- **Bead ratios:** with a ±30–50° collection cone the model reproduces the measured 0.5/1 µm ratio.
- **Wavelength alone:** for non-absorbing cells, 488 and 532 nm agree within 0.03 log in bead units.
- **With realistic absorption** (k(440) ≈ 0.01), green and carotenoid-rich cells scatter
  relatively more at 532 nm, with the difference growing with size:
  - +0.1–0.15 at 50–60 µm³ (observed on the same 2026 cells: +0.09–0.15)
  - +0.3–0.45 at 1000–3000 µm³ (the gap between the calibrations: +0.3–0.4)
- **Cryptophytes** (phycoerythrin absorbs at 532 nm) go the other way.

**Caveat, scatter geometry changed between the calibrations.** Thermo service reports (see
`attune_optics_changes.md` in the shared notes) record blocker-bar (FSC obscuration) adjustments in
Jan 2018, 3 Jul 2018 (between AR29 and EN617, after a failed performance test), 24 Jan 2019
(one week before EN627, service call for "reduced scattering signal", with a Contrad flow-cell soak),
6 Aug 2019 (twice, with a blue-laser realignment), 22 Feb 2021 (between EN661 and EN668), and 2–8 Jul 2024 (with a flow-cell replacement, between EN715 and EN720).
They also record a blue laser replacement on 22 Sep 2022 (realigned 29 Nov 2022),
another blue realignment on 21 Jun 2024, and PM alignment checks on 23 Oct 2019, 13 May 2022 and
12 Feb 2026. Bead normalization removes gain changes, but not a change in the collection cone,
which shifts large cells relative to the 1 µm bead. Part of the 2019-vs-2026 gap could be geometry
rather than pigment.

**Bead size ratios across cruises** (`bead_ratio_history.m`). These are 1/0.5 µm and 6/1 µm
peak ratios from every FCB bead run in each cruise's `beadstat.mat`. Both beads in a ratio come
from the same run, so gain cancels. Voltages were the same from EN644 to HRS2609 (SSC 220, FSC 280,
GL1 220), so any steps in that period come from the optics (or a bead lot change), not from settings.

![bead ratios](../output/pt_transfer/bead_ratio_history.png)

- **FSC moves with the service events.** The 6/1 ratio:
  - goes up about 0.10 after the Feb 2021 blocker-bar adjustment (EN661 1.14 → EN668 1.23)
  - drops about 0.18 across the Sep–Nov 2022 blue-laser replacement (AR70B 1.29 → EN695 1.10)
  - goes up about 0.16 across the Jun 2024 realignment and the Jul 2024 flow-cell replacement
    with blocker-bar adjustment (EN715 1.06 → EN720 1.22)

  So FSC normalized to beads is not comparable across these periods for large particles.
- **SSC (488 nm):** the 1/0.5 ratio stays within ±0.02 (0.82–0.86). The 6/1 ratio drops about
  0.06 at Feb 2021 (1.02 → 0.95), then falls slowly to about 0.89 in 2026. In total, 6 µm beads
  read about 0.1 log lower than 1 µm beads in 2026 than in 2020.
- **GL1 (532 nm scatter through OD2, used for large cells since Aug 2019):** stable. The 1/0.5
  ratio is 0.77–0.80 and the 6/1 ratio is 1.29–1.32, except for a −0.04 step between AE2426
  (Nov 2024) and EN727 (Jan 2025). The between-cruise bead checks
  (`generate_between_beadstats`) place it. The 11 Dec 2024 bead mix is not the cause: GL1 6/1 is
  1.30–1.33 in both the old-mix runs (3–6 Dec) and the new-mix runs (11–17 Dec). The step comes
  between 17 Dec 2024 (1.32) and 14 Jan 2025 (1.25), during the low-signal peak doubling in the
  lab log. After the 11–14 Feb 2025 flow-cell replacement and PZT power adjustment, it settles at
  1.26–1.29. The 1 µm GL1 peak also became much tighter then (rsd 0.064 → 0.03–0.04).
  So the 2025–26 GL1 size scale for large particles sits about 0.03–0.04 log lower relative to the
  1 µm bead than in 2019–2024. The new mix shifted SSC and FSC 6/1 by +0.02 to +0.03. The AR104 GL1 1/0.5 ratio (0.55) comes from its lower GL1 voltage (180 V), where the
  0.5 µm bead sits near the floor.
- **Before Aug 2019** the cruises aren't comparable: OD2 placement and voltages differ. The
  PT-transfer cruises (EN608 to AR31A) show transferred constants, not measurements.
- **For volumes:** after 2019, large cells take their size from GL1, which holds to about ±0.03,
  and small cells take it from SSC near the 1 µm bead, which holds to ±0.02. So the merged volumes
  are consistent across cruises to within these amounts. The 0.1 SSC drift at 6 µm matters only for
  any use of SSC alone at large sizes.
- **For the 2019 vs 2026 calibration gap:** the beads can't separate geometry from pigment,
  because the calibrations used different channels and OD2 placement. The 6/1 ratio in the
  2026 large-cell channel (GL1, 1.29) is about 0.06 above the pre-Aug 2019 OD2-on-SSC value
  (1.23). If cells behave like beads, the configuration explains about 0.06 of the 0.3–0.4 gap,
  which leaves most of it to pigment absorption.
- **PT transfer across blocker-bar adjustments:** the transfer offsets were validated on AR34B,
  RB1904, TN368 and EN644, with residual RSD 0.005–0.012. Those cruises fall on both sides of the
  6 Aug 2019 adjustment, so the offsets appear robust to it. That supports using them for EN617
  and AR31A, which come after the 3 Jul 2018 adjustment.

Cells in the merge window (≈ 5–30 µm³) are too small for this to matter (model +0.03–0.07; field
+0.03), so the SSC/GL1 merge is consistent. Composition matters most for large cells, and differs
between the two wavelengths.

![Mie](../output/pt_transfer/mie_488_532.png)

The same pigment physics shows up more cleanly in the **chlorophyll excitation ratio
GL4/BL3** (ex 532/488). In the 2026 cultures it orders the groups as follows, largely
independent of size:

| Group | log10(GL4/BL3) |
|---|---|
| Green | −0.9 to −1.1 |
| Haptophytes | −0.8 |
| Diatom and cryptophytes | −0.6 to −0.75 |
| Dinoflagellate (Heterocapsa) and coccolithophore (SE62) | −0.4 |
| Cyanobacteria | −0.1 to −0.3 |

![pigment ratios](../output/pt_transfer/culture_pigment_ratios.png)

**Field eukaryotes** (15 current-layout cruises, 8 files each, ~490,000 eukaryote events;
`field_pigment_map.m`, rerun 15 Nov 2026 with the current classifier). This uses the excitation ratio in bead units (GL4 − BL3, which removes
drift in the two lasers' relative power), so the values are offset from the raw ratios above.
On this scale the culture groups sit at: green −0.42 to −0.58, haptophytes −0.27 to −0.34,
diatom and cryptophytes −0.07 to −0.12, Heterocapsa and SE62 +0.1, Syn +0.16 to +0.43.

**2019 cultures on the same scale** (squares in the figure). These are the March/April 2019 runs
(old layout, OD2 on SSC, green chl 680/40 on file channel GL3-H). Their volume comes from the 488 nm
calibration. They land where the 2026 cultures do, after a filter-layout change and seven years:

| Group | 2019 | 2026 |
|---|---|---|
| Green (Micromonas, Nano, Dunaliella) | −0.45 to −0.55 | −0.42 to −0.58 |
| Haptophytes (Pavlova, I. galbana, Prymnesium) | −0.17 to −0.27 | −0.27 to −0.34 |
| Cryptophyte | −0.08 | −0.07 to −0.12 |
| Syn | +0.36 | +0.16 to +0.43 |

- **Dinoflagellates differ:** the 2019 dinoflagellates span −0.38 (*Alexandrium minutum*,
  AMBOPO, ~3800 µm³) to −0.18 (*H. triquetra*), and the raphidophyte (*H. akashiwo*, −0.17) sits
  with the haptophytes, while the 2026 *Heterocapsa* sits at +0.12. Dinoflagellates are not one
  pigment group on this ratio (range about 0.5 log).
- **SE62 is a coccolithophore**, so a haptophyte, yet it sits at +0.09, well above the other
  haptophytes. On this ratio alone it would pass for a dinoflagellate.
- **Pptp02** (identity not confirmed here; ~4200 µm³) sits at −0.39.

- Small eukaryotes (≤ 3 µm³) sit at about −0.4 to −0.5, the green (prasinophyte) values, in
  both seasons.
- The ratio rises with size towards the haptophyte and diatom values (about −0.3 to −0.1 above
  100 µm³). That is consistent with the shift in community composition expected with size.
- Class 1 (eukaryotes without PE) has an upper edge near −0.12, and cryptophytes (classes 3/4)
  fill the space above it. Run on the cultures, the classifier puts Heterocapsa and SE62 99–100%
  in class 1, T. weissflogii 87–90% (6–7% in class 4), and the real cryptophytes 98–100% in
  class 4. So the edge is not diatoms or dinoflagellates being pushed into the cryptophyte
  classes, at least for these cultures.
- **The summer "stripes" of low-ratio cryptophytes in the first version of this map were an
  artifact.** They came from EN644 alone (17,246 class 4 events at a green-like −0.83). Its
  `FCSfileinfo.mat` lists 19 `Dockwater_filter_config_change` files from 6–15 Aug 2019, before the
  green-laser layout change of 16 Aug (4 with QC_flag 1).
  - The classifier code of 14 Nov read them with the current channel map. It took file GL2-H (then
    620/15, which picks up chlorophyll from green cells) as PE, and GL1-H (then PE) as scatter. That
    turned green cells into class 4 and gave the fixed-volume stripes.
  - The map now skips those files. EN644 then has 167 class 4 events at +0.20, like the other
    cruises, and nothing else changed.
  - The EN644 products never included these files: the old wrapper excludes `Dockwater`. The
    redesigned wrapper has been asked to keep that exclusion.

![field pigment map](../output/pt_transfer/field_pigment_map.png)

## 6. Uncertainty

- **Composite curve:** constrained to roughly ±25–60% across most of the size range (95% CI of the
  fitted line). A single culture, i.e. a given taxon, scatters ~×4 either way (rmse 0.23–0.26 log).
  Diatoms lie above the line (more volume per unit scatter), and carotenoid-rich cells lie below
  it, most of all at 488 nm.
- **Coulter modes:** the noisiest small cultures (Micromonas, Syn 8113) and flat-topped
  distributions (Pptp02, 2019) are uncertain by ~0.05–0.2 log in volume.
- **Bead references:** ≤ 0.02 log within a configuration. EN608 and AR28B used BL3 and green-chl
  695/40 filters; their fluorescence (not scatter) references rest on an assumption.
- **Not correctable:** EN627 scatter. The optics were degraded in Feb 2019; a 24 Jan 2019 service
  call for low or unstable SSC included a blocker-bar adjustment and a Contrad flow-cell soak.

## 7. What changed in the code

| File | Change |
|---|---|
| `Attune_SC2vol.m` | SSC-H: 1.1962 / 1.0826 (11 Sep values in comments). New case `SSC-H_488_2019`: 1.4066 / 1.2109. SSC-A not refit |
| `batch_mergedSSC2volume.m` | Merge window in bead units (`cfg.gl1_merge_bead`). For `p.OD2setting` ≠ `'GL1'`: no merge, `bead_reference` normalization, decompression when 'None', 488 nm calibration, `vol_flag`, `ssc_linear_bdnorm`, notes |
| `generate_attune_table.m` | Flagged cells (`vol_flag`) are counted as > 10 µm in the size bins (the lower bound is ≈ 9.6 µm ESD at 160 V); their biovolume and carbon keep the lower-bound volume |
| `ssc_decompress.m` (new) | Inverts SSC compression without OD2; voltage-dependent knee; flag and lower bound |
| `classifier_dev/classifier_config.m`, `assign_class_v2.m` | `cfg.gl1_merge_bead = [0.5 2]` replaces raw-count `cfg.gl1_merge` |
| `Calibration Curve/compile_cc_histograms.m` | Coulter modes per log diameter (`CCSummary_saved_14Nov2026.mat`) |
| Cruise data | `beadstat.mat` installed for EN608, AR28B, AR29, EN617, AR31A; `FCSfileinfo.mat` and `beadstat.mat` made for AR104 |

**Can spectral channels reduce the culture calibration residuals? (tested 24 Nov 2026, scratch analysis)**
Calibration residuals (log Coulter volume − fit on merged scatter) were regressed on per-culture
spectral ratios, with leave-one-out (LOO) cross-validation.
- **2026 (13 cultures, no T. weissflogii; fit rms 0.17, LOO 0.20):**
  - Scatter ratio 532/488: no relation (r = 0.09). LOO 0.215, slightly worse.
  - Chl excitation ratio GL4−BL3 (bead units): r = 0.56, p = 0.05. LOO 0.177, coefficient +0.33.
    The sign matches the Mie absorption picture: green cells (low ratio) scatter more at 532 nm
    and are oversized. But the effect rests on Dunaliella and I. galbana/Isochrysis; Pavlova and
    Nano don't follow it.
- **2019 (12 cultures, SSC 488 with OD2):** pigment ratio r = 0.06. LOO gets worse (0.24 → 0.26).
- **Some residuals belong to the culture and recur seven years apart:** I. galbana +0.18/+0.17,
  Micromonas −0.15/−0.19, Pavlova −0.19/−0.39. This points to shape or refractive index, not noise,
  and none of these channels captures it. The diatom outlier (+0.63) has an ordinary pigment ratio.
- **Adding chl fluorescence intensity** (BL3 or GL4) lowers LOO to 0.16–0.18. But it is a second
  size proxy, it varies with photoacclimation in the field, and BL3 saturates for the three
  largest cultures. Not recommended.
- **Verdict:** not worth adding with 12–13 cultures. More cultures per group, especially diatoms,
  would be needed before trying group-specific calibrations keyed on the classifier groups.

## 8. FSC sizing for high side-scatter nano-Euks (class 12, Dec 2026)

### The problem
Some spring and autumn cruises have a separate cluster of no-PE Euks with the forward scatter
(FSC) and chl of ~5 µm cells but 10–30× their side scatter. The side-scatter calibration
(sections 3–4) puts them at 12–18 µm. That is where Attune's Euk spectrum on HRS2303 has a bump
IFCB does not see: IFCB/Attune ≈ 2.7 at 7–8 µm and ≈ 0.2 at 15 µm. Calcite plates would give
this signature, so they may be coccolithophores, but identity is not confirmed (IFCB images
not checked).

![HRS2303 example](../output/pt_transfer/hrs2303_cluster_example.png)

**Where it is.** It is found by side-scatter excess, dS: merged SSC/GL1 size minus the 30th
percentile size of the file's class-1 Euks in the same FSC × chl (BL3) cell (0.1 log cells).
The cluster is a second mode at dS ≈ 1.1–1.8; ordinary Euks only make a tail reaching ~0.9.
The cluster is not FSC-saturated: 0 of 3,571 cluster-core events on 60 HRS2303 files, with
FSC-H at a median of 30% of full scale.

A scan of 40 evenly spaced runs per cruise covered 37 cruises. Mode ratio = events at
dS 1.1–2.1 over events at 0.7–1.0.

| Mode ratio | Cruises |
|---|---|
| Clear | HRS2303 May 2023 (6.2), AR77 Oct 2023 (3.1), AR78 Oct 2023 (2.5), AR39B Oct 2019 (2.4), EN657 Oct 2020 (1.8), AR66B Apr 2022 (1.8), AR29 Apr 2018 (1.3) |
| Weak, ~1 | AR61B Nov 2021, AR43 Mar 2020, AR70B Nov 2022 |
| None, < 0.5 | Every Jun–Sep and mid-winter cruise |

So it is a spring (Mar–May) and Oct–Nov feature.

![cross-cruise](../output/pt_transfer/cocco_cross_cruise.png)

**Interaction with the large-cell rescue** (assign_class_v2 `large_euk`, 2026-12-17a). On 12
high-cluster HRS2303 files:
- 1,533 cluster events are in Euk classes with the rescue on, against 254 with it off.
- The rescue's "large Euks" reference (the file's largest 10% of no-PE Euks) is the cluster
  itself there.
- Elsewhere about half the cluster is unassigned. 14–50% sits below the chl:size detritus cut.

### FSC-H calibration (July/Aug 2026 cultures)
Script: `classifier_dev/pt_transfer/fsc_sizecal_2026.m`. It uses the same culture rows, bead
normalization and mode method as the 14 Nov SSC-H fit:
- one row per culture, T. weissflogii (pooled) kept, I. galbana/Isochrysis averaged;
- Attune mode = KDE peak of log10 FSC-H divided by that day's 1 µm bead FSC-H;
- Coulter mode per log diameter (`CCSummary_saved_14Nov2026`).

Two choices differ from the SSC-H fit:
- **Syn 8113 is left out.** Its FSC-H (median ~3,400 raw) is close to the ~2,400 raw that
  non-scattering background events read on FSC-H (`scatter_study/PRO_HBAC_SCATTER_SUMMARY.md`:
  FSC carries no Pro or bacteria signal). Field Syn are lower still: median ~1,800 raw on
  HRS2303. Syn 7335 (36,500 raw) and Micromonas (17,600) are well above the noise.
- **The fit is quadratic.** FSC flattens with size above ~4 µm: Isochrysis 4.6 µm and SE62
  14.8 µm differ by only 0.3 log in FSC.

**Result (11 cultures):**
`log10 V = 1.0036 x² − 0.0663 x + 0.3825`, with x = log10(FSC-H / 1 µm bead).
- Refit 21 Dec 2026 with log-space 1 µm bead modes (`AttuneSummary_saved_19Dec2026.mat`);
  was 1.0048 x² − 0.0785 x + 0.3864 (+0.002 log V at x = 0.5, +0.007 at 1, +0.012 at 1.5).
- rms 0.235 log V (0.078 log diameter). A line gives rms 0.315.
- The vertex is at x = 0.03: hold V constant below it.
- Valid only well above FSC noise (x above ~0.5). Never for Syn, Pro or bacteria.
- Largest residuals: SE62 +0.38, Heterocapsa +0.29, Rhodomonas +0.29, Crypto −0.33, Isochrysis
  −0.31, T. weissflogii −0.27.
- The top of the range sits near the FSC ceiling: T. weissflogii FSC-H mode 935,000 of 1,048,575.

![FSC calibration](../output/pt_transfer/fsc_cal_2026.png)

**Before Aug 2019** use the 2019 culture FSC-H fit:
`log10 V = 1.461·log10(FSC-H / 1 µm bead) + 0.4565`. It is in
`\\sosiknas1\Lab_data\Attune\Size_calibration_March2019\Attune\FitResults_saved_FSC-H_01Apr2026.mat`
(`size_calibration_fit_march2019_v2.m`, linear-bin modes, not refit). **Open problem:** on
pre-2019 cruises the FSC route does not agree with side scatter for ordinary 4–8 µm Euks.
- With the 2019 FSC-H fit, FSC reads them 1.43–1.88× larger than their side-scatter size
  (panel B, blue squares). The 2026 FSC fit gives 1.2–1.75×.
- The pre-2019 side-scatter calibration agrees with IFCB as well as the current one does, so
  the offset is probably on the FSC side. Pre-2019 FSC references rest on the PT
  performance-test transfer, and FSC sensitivity was low and noisy through Feb 2019
  (section 2 and README).
- The pre-2019 clusters come out at 7.9–8.9 µm by the 2019 FSC fit (AR29 8.8 µm, against
  18.7 µm by side scatter). That is probably still ~1.5× too large.

**Why the 2019 fit fails:**
- The 2019 cultures fall on the same curve as pre-2019 field Euks in the mid range: Pavlova,
  I. galbana, Dun, Crypto and Prymnesium.
- But FSC levels off for the four large 2019 cultures, 12–19 µm (Htriq, H. akashiwo, Ambopo,
  Pptp02, all at FSC 1.57–1.62). They pull any fit through them steeply upward, so the 2019
  fit overestimates in the 4–8 µm range.
- A quadratic on the 2019 cultures does not fix it (rms 0.42 log V, against 0.24 for 2026).
  Ordinary Euks still read 1.1–2.0× too large.

![2019 FSC calibration](../output/pt_transfer/fsc_cal_2019.png)

**Chosen for pre-2019 (user, 17 Dec 2026): per-cruise anchor, flagged as less certain.**
- Use the 2026 quadratic with FSC shifted by a per-cruise constant δ (log10 FSC):
  x' = x + δ.
- δ makes the median FSC-H volume of ordinary 4–8 µm class-1 Euks equal their median
  side-scatter volume. Those Euks are taken with dS < 0.5 and x > 0.5.
- On the 40-run scan, recomputed 21 Dec 2026 for the refit FSC-H quadratic (each δ moved by
  −0.004; anchored cluster sizes unchanged to 0.01 µm):

  | Cruise | δ (17 Dec, old fit) | δ (21 Dec, refit) |
  |---|---|---|
  | EN608 | −0.249 | −0.253 |
  | AR28B | −0.245 | −0.249 |
  | AR29 | −0.213 | −0.216 |
  | EN617 | −0.303 | −0.307 |
  | AR31A | −0.147 | −0.151 |
  | EN627 | −0.035 | −0.038 |
  | AR34B | −0.126 | −0.130 |
  | RB1904 | −0.125 | −0.129 |
  | TN368 | −0.158 | −0.162 |

  - RB1904 and TN368 came from a separate run of v2 2026-12-17b on 40 files each, whose event
    data were not saved. Their 21 Dec values are the 17 Dec values shifted by the change of
    the curve over their Euks' FSC range (−0.0023 to −0.0040; −0.004 used), not a rerun.

  - Within a cruise the per-file δ varies by IQR 0.05–0.12, so one constant per cruise
    holds.
  - The shifts are about the size of the FSC reference changes the PT transfer found
    (−0.11 to −0.22; README), which supports an FSC-reference offset as the cause.
- **Cluster sizes after anchoring:** AR29 18.7 → 4.9 µm (unanchored 2026 fit 7.5, 2019 fit
  8.8). Other pre-2019 cruises 3.1–4.9 µm, in line with the current-layout clusters
  (3.8–5.0 µm).
- **Not applied from Aug 2019 on.** There the same δ is small for Oct–May cruises (−0.10 to
  +0.04; −0.004 each after the refit) and reflects community differences, not a calibration offset. It runs −0.16 to −0.20
  in summer.
- **Flag:** pre-2019 class-12 volumes carry a size flag (higher uncertainty: an
  FSC-to-side-scatter transfer, not a direct culture calibration).

### Checks
Panel A compares the HRS2303 cluster's size by method:

| Method | Median ESD |
|---|---|
| Side scatter (current) | 13.8 µm |
| Culture FSC-H calibration (21 Dec refit; was 5.7, +0.8%) | 5.7 µm |
| Inverse of the field FSC–size curve of ordinary Euks | 4.7 µm |
| Pulse shape (area/height, FSC, BL3, GL4) | 5–7 µm |
| IFCB 7 µm peak × 0.89 size factor | 6.2 µm |

The inverse field curve and conditional lookups (median size at a given FSC) come out low:
regression toward the many small cells.

Panel B checks the calibration against side-scatter size, per cruise, on ordinary 4–8 µm Euks
(not the cluster):
- Oct–May cruises since Aug 2019 agree within 0.91–1.22× (median 1.07); about 0.7% higher
  with the 21 Dec refit (δ −0.004 on the scan).
- Jun–Sep cruises read 1.04–1.49× larger by FSC (about 0.7% higher after the refit). Summer Euks have less side scatter per FSC.
  The cluster has not been seen in summer.
- Before Aug 2019 (2019 FSC-H fit): 1.43–1.88×. See the open problem above.

Cluster sizes, side scatter → FSC-H calibration (21 Dec refit; 0.6–0.9% larger than the
17 Dec fit):

| Cruise | Side scatter | FSC-H |
|---|---|---|
| HRS2303 | 14.9 µm | 5.6 µm |
| AR77 | 11.3 µm | 5.0 µm |
| AR66B | 14.6 µm | 5.9 µm |
| AR39B | 14.5 µm | 4.3 µm |
| EN657 | 13.6 µm | 4.6 µm |
| AR78 | 11.3 µm | 4.4 µm |
| AR29 | 18.7 µm | 4.9 µm (anchored; 2019 fit 8.8) |

![sizing check](../output/pt_transfer/fsc_cal_class12_check.png)

### Decisions (user, 17 Dec 2026)
- **New class 12**, "high side-scatter nano-Euk, possible coccolithophore". It gets its own
  table column (like 6 and 10), is not in the Euk columns, and includes the part below the
  detritus cut.
- **Size** class 12 from FSC-H with the 2026 quadratic: as is from Aug 2019 on, and with a
  per-cruise FSC anchor before that, flagged as less certain. The 2019 FSC-H line was tried
  and not used.
- **Syn 8113 dropped** from the FSC fit (FSC noise).
- The `large_euk` rescue must not take these events or use them as its reference.

Rule (in `assign_class_v2.m` since v2 2026-12-17b; preserved runs too since discrete 2026-12-17a;
`cfg.sig.class12`):
- **Candidates:** class 0 or 1, no PE, FSC 0.8–1.75, neither FSC nor BL3 saturated,
  chl:size above −0.3, chl at least 0.5 above its floor. Time bursts, late starts and start
  transients are left out.
- **dS:** each candidate's size minus the 30th-percentile size of the file's no-PE class-1
  Euks in the same FSC × chl cell (0.2 log cells, then 0.1 where they hold 10 Euks).
- **Gate (2-D gap):**
  1. Find the blob's centre: median FSC and chl of candidates with dS > 0.85.
  2. Histogram dS for candidates within ±0.15 FSC and ±0.35 chl of that centre (0.05 bins,
     3-bin running sum).
  3. The file passes when the lowest point between dS 0.5 and 1.1 is at most 0.3× the peak
     above it, and at least 5 events lie above it.
  - Building the histogram near the blob is what lets the weakly separated AR95 and EN727
    blobs pass (excess ~1.0, with strays at lower FSC).
- **Class 12:** candidates above that lowest point whose chl:size is no more than 0.5 above
  the blob's median. This drops the chl-ceiling smear on EN727; the user called the blob
  class 12 and the smear not.
- **Order:** class 12 runs before `large_euk`, so the rescue neither takes these cells nor
  uses them as its reference.
- **Not used:** GL4 in place of saturated BL3. Filled events land at chl 3.0–3.5 (large
  bright Euks), and the EN727 smear sits just under the ceiling, unsaturated.
- **Gates tried first:**
  - **Fixed windows** (≥ 10 at dS 1.1–2.2 and ≥ 1.5× those at 0.7–1.0). The blob counted
    against itself when its dS sat at 0.8–1.3 (AR77 12 and 15–16 Oct).
  - **1-D valley.** It missed most AR95 files.
- **Whole cruises**, all regular files, with the prototype on the existing class files:

| Cruise | Files passing | Class 12 /ml | Euk biovolume moved | Median FSC diameter |
|---|---|---|---|---|
| HRS2303 | 66% | 108 | 45% | 5.5 µm |
| AR77 | 74% | 173 | 21% | 4.9 µm |
| AR66B | 80% | 97 | 10% | 5.8 µm |
| AR39B | 34% | 7.5 | 0.4% | 4.0 µm |
| EN657 | 59% | 23 | 8% | 4.5 µm |
| AR29 | 61% | 42 | 25% | ~5 µm (anchored) |
| AR78 | 44% | 53 | 12% | 4.3 µm |
| AE2426 | 49% | 42 | 4% | 5.8 µm |
| AR104 | 11% | 5.9 | 0.8% | 4.9 µm |
| AR95 | 62% | 56 | 10% | 5.9 µm |
| EN727 (Jan) | 39% | 28 | 10% | 5.4 µm |
| EN668 (Jul) | 6% | 2.4 | 0.6% | 5.2 µm |

- **Agreement with the prototype:** on 12 test files the classifier's class 12 counts match
  within ±6 events.
- **Volumes** (`volume_file` `class12_volume`):
  - FSC-H from the class file's bead reference, then the 2026 quadratic.
  - Before Aug 2019, FSC is first shifted by `class12_fsc_anchor` (flag 1).
  - RB1904 −0.12 and TN368 −0.16, computed with v2 2026-12-17b on 40 runs each. AR34B
    computed the same way gives −0.11, within 0.02 of the scan's −0.13.
  - SR1812, AR32, AL and HB1907 have only preserved samples, so they need no anchor.
    Any other pre-2019 cruise would get the median anchor (flag 2).
  - AttuneTable columns: `Euk_high_SSC_count`, `_biovolume`, `_carbon` and
    `Euk_high_SSC_size_flag`.
  - Since v2 2026-12-19a the gate is a 2-D group rule with a sparse tier; sparse-tier files go
    to `Euk_high_SSC_sparse_*` (rules: `CLASSIFIER_RULES.md`, class 12).
- **Preserved runs** (user call 17 Dec 2026):
  - Preserved CHL runs show the same blob: AR77 9 of 36 runs, EN727 13 of 65; EN657, AR39B
    and AR66B essentially none.
  - DiscreteTable `euk_high_ssc_*` columns, not in `euk`; `merge_discrete_tables` extra
    "euk_high_ssc".
  - Volumes use the live FSC-H calibration with lab beads and no shift.
  - Test runs:

    | Cruise | Run | Class 12 /ml | Median diameter (live) |
    |---|---|---|---|
    | AR77 | C18N06 | 150 | 4.3 µm (4.9 µm) |
    | AR77 | C02N08 | 116 | 4.0 µm (4.9 µm) |
    | EN727 | C06N06 | 116 | 6.7 µm (5.4 µm) |
    | EN727 | C06N15 | 106 | 7.4 µm (5.4 µm) |

  - The preserved blob sits a little closer to the Euks in side-scatter excess, and its
    size doesn't track live consistently: smaller than live on AR77, larger on EN727.
    Preserved class 12 sizes are uncertain.
- **FSC saturation:** class 12 raw FSC-H has a median of 0.30–0.40 of the file maximum and
  never reaches it (9 files). FSC-H flattens with size there: ±0.1 log FSC is about ±21% in
  diameter. FSC-H is kept rather than FSC-A, which is less stable across samples (flow-rate
  disruptions; user call).

**Not done yet:**
- Class 12: no cruise reclassified yet. IFCB has no small-coccolithophore class: small cells sit in
  nanoplankton_mix, and the IFCB coccolithophore classes are mainly larger types.
- Class-file volumes have not been regenerated for any cruise (rerun wrapper steps 5–6).
- `compile_attune_histograms.m` still makes linear-bin modes.
- SSC-A coefficients are not refit.
- Possible 4th bead size for the Mie collection-cone fit (not used yet): a 9 µm bead run 11 min
  after an FCB mix at the same settings (21 Jan 2020, current layout, OD2 on GL1, SSC 220; also
  SSC 180 and two runs after a filter swap). `\sosiknas1\lab_data\Attune\ATX_FSC_misc_experiments\
  bead_hv_experiment2\filter_swap_experiment\` ("filter experiment neutral.fcs" then "neutral 9um
  beads.fcs"). Bead material/refractive index unknown; check before using.
- Don't rerun wrapper step 4 on EN608, AR28B, AR29, EN617 or AR31A: it would overwrite the
  installed bead tables. Rebuild them with `classifier_dev/pt_transfer/make_perf_beadstat.m`.
