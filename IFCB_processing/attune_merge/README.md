# Attune–IFCB size-spectrum merge (redesign)

New code for merging Attune flow cytometry and IFCB imaging size spectra. It
replaces, step by step, `IFCB_Attune_size_merge_group.m`,
`IFCB_Attune_size_merge_discrete_withhbac_highres.m`,
`IFCB_Attune_size_class_compare_plots.m` and
`save_groupsTable_byCruise_IFCBattune_merged.m`, which stay as they are as the
baseline to compare against.

## Why a new structure

The old scripts fix too much at extraction time: the size bins, the Attune
class grouping (old class codes), the paths (sosiknas1) and, in the product
step, a hand-made per-cruise crossover table (`cutoffTable_bycruise`). Changing
any of them means re-reading every class file. Outputs carry no record of the
code, the inputs or the settings that made them.

## Layers

**A. Fine-bin spectra, one pair of files per cruise** (`run_fine_spectra`)

- `extract_attune_spectra`: for every Attune file in the cruise's AttuneTable,
  count, carbon, biovolume and surface area per fine ESD bin, **for each Attune
  class (0–11) separately**, stored as sparse `[files x bins]` matrices. File
  metadata kept with them: start/stop time, volume analyzed, QC_flag,
  Review_exclude, Pro_measured / Pro_count NaN (Pro settings), class file
  present, size calibration (`size_cal`), classifier tag.
- Attune folder: `bead_calibrated` when it has an AttuneTable, otherwise
  `ifcb_calibrated` (AR28). The old code always used `ifcb_calibrated` for
  EN608, EN617, AR28, AR29 and AR31; set `cfg.attune_ifcb_calibrated` to that
  list to reproduce it.
- `size_cal` per class file: `bead` (beadSSCmean, merged SSC/GL1 calibration),
  `bead_pre2019` (ssc_bdnorm, SSC-H against the 1 �m bead, cruises before
  Aug 2019), `old_pipeline` (class files from before the redesign, field
  `volume`: old SSC-A/GL1 calibration and **old class codes**, so the class
  grouping does not apply; AR28, AR31, AR79, EN712, EN715, EN720 in Dec 2026),
  or empty (no calibration: left out of matching). `bead_ok` keeps the old code's test
  (beadSSCmean present) for legacy mode.
- `extract_ifcb_spectra`: for every IFCB sample of the cruise (all sample
  types; metadata kept), the same four sums per fine bin for each IFCB group in
  the `lists_group` summary (`protist_tricho`, `Detritus`, `Diatom_noDetritus`,
  ...). IFCB groups are as the IFCB summary defines them and may overlap
  (`protist_tricho` contains the others).
- Per-bin **sums** are stored (not bin-centre values), so any coarser bins whose
  edges are fine-bin edges are exact sums of fine bins: changing bins never
  needs a re-extraction. Carbon is stored as summed per-cell carbon because it
  is not linear in volume.
- Attune spectra are kept **per Attune file**, not per IFCB sample, so the
  match window and file selection are Layer B choices.

Fine bins (`fine_bin_edges`): 24 per decade from 0.1 to 1000 µm, plus the edges
any product is likely to use (0.5, every integer 1–20, 22, 25, 30, ..., 100,
150, 200, 300, 500, 1000 µm), plus 0 and Inf. Log-grid points within 2% of one
of those edges are dropped so there are no sliver bins.

**B. Matching and merging** (`match_samples`, then a merge rule)

- `match_samples`: IFCB samples to Attune files. Underway: Attune files whose
  start time lies within ±`match_window_min` of the IFCB sample time. Which
  IFCB samples and which Attune files count is set in `merge_config` (sample
  type, skip, per-cruise IFCB selection, QC_flag, Review_exclude, class file
  and bead normalization present).
- Merge rule: to come. Plan: per cruise and IFCB instrument, the IFCB/Attune
  ratio per fine bin over the overlap range gives an IFCB lower validity limit
  (efficiency curve) and an Attune upper limit (counting CV, ratio plateau,
  bead calibration range); inside the valid overlap the two are combined by
  inverse Poisson variance; a cruise whose overlap ratio is far from 1 is
  flagged, not corrected. This replaces `cutoffTable_bycruise`.

**Overlap diagnostics** (`run_overlap_diagnostics`, `overlap_ratio`,
`plot_overlap_cruise`, `plot_overlap_summary`): the evidence for the merge
rule. For each cruise, pooled over the matched underway samples, the IFCB and
Attune concentrations per fine bin and their ratio (IFCB/Attune), with 95%
limits from a bootstrap over matched IFCB samples (so they include patchiness
and match-up mismatch, not just counting noise). All IFCB instruments
together and each separately. The old `cutoffTable_bycruise` values are drawn
for comparison only.

- IFCB side: `protist_tricho` (exactly the sum of Diatom_noDetritus,
  Dinoflagellate, Ciliate, Other_phyto and NanoFlagCocco). Ciliates are kept:
  many are mixotrophs with chl fluorescence. They are under 1% of IFCB counts
  below 10 �m, so they don't affect the low end; above 15 �m they are 10�16%
  (median over cruises). Dinoflagellate still includes heterotrophs.
- Each IFCB instrument separately: the IFCB low-end sensitivity depends on
  the instrument's configuration. The per-cruise instrument limits in
  `cfg.ifcb_instruments` are not applied here.
- Attune side: classes 1, 3, 4, 5, 6 (Euk without PE, dim and bright crypto,
  Euk with Syn, Euk PE shift). Classes 0 and 10 are shown in the spectra but
  not counted.
- Outputs in `<out_root>\diagnostics\overlap_ratio\`: one figure per cruise,
  a grid of all cruises, a cruise-by-size-window heat map and table
  (`overlap_ratio_windows.csv`), and `overlap_ratio.mat` with provenance.

**C. Products** (to come): pico/nano/micro tables, EDI tables, transect stats,
made only from Layer B output, each with a manifest.

## Legacy mode

`legacy_reduce` turns Layer A + `match_samples(..., 'legacy')` into the
variables of the old `*_IFCB_Attune_merge_sum_v2.mat` files (old bins, Syn =
class 2, Euk = classes [1 3 4], Pro = class 7 in Pro-setting files with all Pro
in bin 1 at 50 fg C per cell). It exists only to check the new code against the
old: `check_legacy_merge` compares it with the old function run on the same
inputs.

### Check, 16 Dec 2026 (EN727, AR92, AR95)

The old function, with only its paths changed (vast IFCB summaries,
sosiknas2 Attune, local output), was run on the same inputs as the new code.
Result:

- Same IFCB samples. Attune volumes (attuneml, attunemlPro) and all counts are
  identical.
- Attune carbon, biovolume and surface area agree to 1e-15 relative (the sums
  are done in a different order).
- IFCB carbon, biovolume and surface area agree to 1e-6 relative. The IFCB
  features are stored as single, and the new code sums them in double.
- One exception: the old `ifcbHsa` for AR92 and AR95. The old code never
  resets `ifcbHsa` between cruises and fills only the bins that hold cells, so
  when one call runs several cruises, every cruise after the first carries
  rows and empty-bin values from the cruise before. Files made one cruise per
  call are not affected.

Against the 2–4 Dec `_v2` files on sosiknas1, the IFCB side matches the same
way. The Attune side differs by up to a few % (counts) to 15–25% (Euk volume,
AR95 Pro volume) because the class files have been regenerated since.

## Provenance

Every saved file has a `provenance` struct (`provenance_info`): creation time,
git commit of this repository and whether the working tree had changes under
`IFCB_processing/attune_merge`, MATLAB version, the full config, and every
input file with its size and modification date. Attune files also carry the
classifier tag of each class file.

## Configuration

All paths, bins, class names, match window and per-cruise exceptions are in
`merge_config`; pass name/value pairs to override. IFCB summaries are read
from `\\vast\proj\sosiklab\ifcb_products\<project>\summary\`, Attune from
`\\sosiknas2\Lab_data\Attune\cruise_data\`, and outputs go to
`\\sosiknas2\Lab_data\Attune\cruise_data\IFCB_Attune_merge\pipeline\`.

## Known limits (for now)

- Underway only; the discrete path (cast/niskin matching, preserved class
  files) is next.
- Alternating Syn/Euk runs (EN688) are not handled in legacy mode.
- SPIROPA and OTZ IFCB summaries are not on vast yet; they are read from
  sosiknas1 (`cfg.ifcb_project_root`).
- HB1907 has no AttuneTable on sosiknas2 and is left out.
- Depends on `biovol2carbon` (Attune folder) being on the path.
