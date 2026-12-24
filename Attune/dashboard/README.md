# Attune results dashboard

A browser page for one cruise at a time, showing:
- underway and preserved concentrations by time, latitude, longitude and depth
- run-type comparisons:
  - underway vs bottles in a time window
  - CHL vs pro runs
  - SYBR vs other runs
  - underway Pro vs non-Pro settings
- cell-volume heat maps by class

## Export (MATLAB)

The export is the `dashboard` step of `process_cruise`, after `metadata` and part of "core". So a full rerun, or the cruise console's "steps that need work", keeps the dashboard current. The console's "dashboard" column shows "stale" when the class files or the underway match table are newer than the export. Review decisions never make it stale, because the page reads them live.

```matlab
process_cruise("EN727", Steps="dashboard")     % underway
process_cruise("EN727", Steps="dashboard", Sample="preserved")
```

Or call the export directly:

```matlab
addpath Attune\dashboard
dashboard_export("EN727")                      % underway + preserved, then rebuild the index
dashboard_export("EN727", Sample="preserved")
dashboard_export("EN727", Force=true)          % reread every class file
```

The export reads the class files directly, not AttuneTable or DiscreteTable. It writes the following, per cruise and sample type, to `<cruise>\bead_calibrated\dashboard\` or `<cruise>\preserved\bead_calibrated\dashboard\`:

- `samples.parquet`: one row per FCS file or run. Columns:
  - metadata
  - QC: `qc_flag` (old file-level flow QC), `slow_frac` / `slow_exclude` (flow-fault bins: slow particles or SSC pulse fault), `tbreak_frac` / `tbreak_exclude` (event record broken partway), `default_exclude` (1: excluded unless reviewed, as AttuneTable `Review_exclude`; class files without the record-break check fall back to `qc_flag` 0, underway only). The page's "drop files excluded by default" box uses `default_exclude` and a file's review status overrides it. Rows reused from an older export lack these columns until `Force=true`.
  - `n_<group>`, `bv_<group>` (µm³), `pc_<group>` (pg C)
  - groups: classes `c0`–`c11`, Syn types per Syn-bearing class, bacteria `c9_LNA` / `c9_HNA`, flags
- `sizehist.parquet`: `id`, `group`, `bin`, `count`, for nonzero bins of log10 cell volume (1/16 decade).
- `meta.json`: format version, groups (labels, colours), bin edges, class scheme.

Reruns reread only class files that changed. EN727 takes about 55 s for 2230 underway files (26 workers) and 4 s for 134 preserved runs. `dashboard_index` rebuilds `cruise_data\dashboard\cruises.json` and copies the page there.

The files are plain Parquet, so they can be read outside MATLAB. Examples (Python):

```python
import duckdb
duckdb.sql("""SELECT file, t_start, n_c2 / vol_ml AS syn_per_ml
              FROM '//sosiknas1/Lab_data/Attune/cruise_data/*/bead_calibrated/dashboard/samples.parquet'""")
```

## View

Serve `cruise_data` and open `/dashboard/`:

```powershell
python -m http.server 8770 --bind 127.0.0.1 --directory \\sosiknas1\Lab_data\Attune\cruise_data
```

Then go to http://localhost:8770/dashboard/ (`#EN727` selects a cruise).

The page loads Plotly 2.35.2 and hyparquet 1.32.0 from jsdelivr, so it needs internet access.

To open a file's class review frame, tap or click a point in the underway series. The file name appears under the plot as a link to its review frame, which opens in a new tab, with a "Copy Z: link" button beside it. The line sits under the plot, not over it, so a tap doesn't block the next drag-to-zoom on a tablet. Right-click a point for the same links in a menu. The links are greyed out for a cruise with no review page.
- On the "Discrete" page, a tap or right-click on a point in the section or profile plots links to the run plotted. The bottle's other runs are folded below it, and SYBR runs open in `review\hbac`.
- On the "Compare runs" page, a tap or right-click on a point links to the review frames of the files behind it, one per axis.
  - Preserved runs open in the preserved review page, and SYBR runs in its `review\hbac` page.
  - For underway vs bottles, the line shows the bottle run and the underway file nearest in time. The other underway files in the window are folded below them.
- The links open the cruise's review page (`<cruise>\bead_calibrated\review\index.html#f=<file>`) from the same server.
- **Copy Z: link** copies the `file:///Z:/...` address of the same frame to paste into the address bar. Chrome and Edge won't open `file:` links from a `localhost` page.
  - Set the drive letter of `\\sosiknas1\Lab_data` in the "NAS drive" box. The browser remembers it in localStorage under `nas_drive`, separate from the cruise console's `nas_drive.m` setting.
- For real review work, the Z: link is the safer one:
  - A review page opened from localhost can save decisions through its folder button (Chrome or Edge).
  - But the browser keeps its unsaved decisions separately for localhost and for the Z: copy, because they are different origins.

The underway "overlay" control draws surface temperature or salinity on a right-hand axis. The values come from the cruise's underway match table, `AttuneTable_uw_match.mat` (metadata step). The export uses the first of these columns that has data, and records which one in `meta.json` (`underway_ts_source`):
- Endeavor: `tsg1_sst` / `tsg1_salinity`, then `tsg2_*`
- Armstrong and Atlantis: `sbe48t` / `sbe45s`
- Sharp: `water_temperature_degree_c` / `salinity_psu`

The exported values are as recorded. The page leaves salinity below 20 (`SAL_MIN` in `dashboard.js`) off the overlay as TSG dropouts, e.g. 0.1 on AR104, and the legend says how many it hid. Temperature is drawn as is.

"Drop files marked exclude in review" reads `review_decisions.csv` next to the `dashboard` folder each time a cruise loads. Decisions saved after the export count without re-exporting. The export's own `review_status` column is used only if the page can't read the file.

How the page computes values:
- Concentrations are `n / vol_ml`.
- For preserved runs, counts are time-gated and `vol_ml` is the gated volume.
- Classes are mutually exclusive. Tick several groups and "plot the sum" to combine them, e.g. Euk + Euk PE shift.
- "Run per group" follows DiscreteTable's rules:
  - Syn: PE run, else CHL
  - Euk-like: CHL run, else PE
  - Pro: pro run, else CHL
  - bacteria: SYBR run
- Pro lower bounds are drawn hollow:
  - underway files without Pro settings
  - preserved CHL runs with `pro.lower_bound`

  The size distributions leave those files out of Pro, because only the part above the chl trigger is there. The title says how many files were left out.
