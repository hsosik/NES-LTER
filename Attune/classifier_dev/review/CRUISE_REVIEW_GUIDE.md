# Cruise class review: user guide

The class review page lets you step through every sample file of a cruise and look at
how `assign_class_v2` classified it. Each file is shown as a set of cytograms with
its class counts and QC numbers, and files that look unlike their neighbours are
flagged as **unusual**. You can then record a decision for each file.

There is a separate page, the **bead review** (`bead_calibrated\bead_review\`), for the
bead runs or performance tests. Those are covered at the end.

## Building the page

The page is built automatically by `process_cruise` during the classify step, unless
you pass `Review=false`.

```matlab
process_cruise("EN727")                        % core steps, review included
process_cruise("EN727", Steps="classify")      % reclassify and rebuild the review
review_cruise('EN727')                         % review only: classifies, writes no class files
review_cruise('EN727', struct('files', 200))   % quick look: 200 files spread over the cruise
```

The output goes in `<cruise>\bead_calibrated\review\`:

| File | Contents |
|---|---|
| `index.html` | The page |
| `review_data.js` | Per-file QC numbers and earlier decisions |
| `frames\` | One cytogram image per file |
| `review_qc.mat` | The same QC numbers, for MATLAB |

Preserved (discrete) samples have their own page in
`<cruise>\preserved\bead_calibrated\review\`. SYBR runs have one in `...\review\hbac\`.

The page's HTML is `review_viewer_template.html` with a version stamp added. A template
change therefore reaches an existing page by copying the template over its `index.html`,
with no reclassification.

## Opening the page and saving decisions

Use **Chrome or Edge**. Other browsers can show the page but cannot save to a file.

Saving needs Chrome's folder-access feature, which Chrome blocks for pages opened from
a `\\server\share` path. Open the page in one of these ways:

- **From a mapped drive.** Map `\\sosiknas1\Lab_data` as a drive letter, say `L:`, and
  open `L:\Attune\cruise_data\<cruise>\bead_calibrated\review\index.html`.
- **Through a local web server.** For example, run this in the review folder:

  ```
  python -m http.server 8000
  ```

  Then open `http://127.0.0.1:8000/index.html`.

If you open it from a network path, the save line says so.

Saving the first time:

1. Mark a file. The page then asks for a folder, or you can click **Choose folder** on
   the save line.
2. Pick the cruise's `bead_calibrated` folder, the one above `review`. The page can't open the picker at that folder, so it puts the folder's path on the clipboard. Paste it into the picker's address bar (Ctrl+V, Enter), then click **Select folder**.
3. Allow editing when Chrome asks.

Decisions save to `bead_calibrated\review_decisions.csv` as you work. Next time,
**Reconnect** restores saving with one click, and **change folder** opens the picker at this cruise's folder.

Every cruise's folder is called `bead_calibrated`, so the page checks what is inside instead of the name. It looks for this cruise's class files in `class\`. A folder from another cruise is refused: nothing is saved there, and the save line says which folder to choose.

If saving fails:
- The red text on the save line gives the reason.
- **CSV** downloads the decisions, and you copy the file into `bead_calibrated`
  yourself.
- Until they are saved, decisions are kept in the browser.

Decisions from several reviewers or browsers are merged by file, and the newest change
wins.

## The layout

- **Header.** It has the following controls:
  - ◀ ▶ step through files, and **◀ unusual / unusual ▶** jump to flagged files.
  - The slider moves anywhere in the cruise.
  - The badge shows "ok" or the number of reasons a file is unusual, plus its review
    status.
  - **Skip reviewed** makes the unusual jumps pass over files that already have a
    status.
  - The run selector shows all runs, Pro-setting runs only (SSC trigger, low
    threshold) or non-Pro runs only. Your choice is remembered per cruise.
- **Class counts strip.** It shows the counts of each class through the cruise, on a
  log scale.
  - Red ticks mark unusual files. Ticks above them show the review status.
  - Click the strip to jump to a file. The tick boxes show or hide classes, and the
    x axis can be sample order or time; preserved pages open in cast / niskin order (cast 1 niskin 1, cast 1 niskin 2, ...; runs of one bottle by time, underway discretes last), which the arrows, slider and n / p then follow. Unusual files are still found among neighbours in time.
- **QC metric strip.** It shows one metric through the cruise, with the band its
  neighbours allow (see below). Pick the metric from the menu; it opens on Syn cluster
  size (HNA fraction of bacteria on SYBR pages).
- **Frame.** These are the cytograms for the current file, with fixed axes in
  bead-relative log10 units, so frames are comparable across files and cruises.
  - Size vs chl, and chl vs PE. The first panel is merged chl (BL3, from GL4 where BL3 saturates) against merged size (SSC, from GL1 for large particles); a grey dotted line marks the BL3 ceiling, and the side panel gives the events with chl from GL4. Saturated PE cells (high-PE cryptos, Euks with Syn) get their own GL4 chl after classification (cryptos from GL4 and BL2); a few in files with too few of them to fit stay at the ceiling.
  - Class 12 panel (second): merged size against FSC (FSC-H, log10 relative to the 1 µm bead), for no-PE events only: Euks, high-SSC nano-Euks (class 12) and unassigned events with chl at least 0.5 log above the BL3 floor (chl-free particles are left out). Class 12 has the FSC and chl of ~4–6 µm Euks but 10–30x their side scatter, so it sits as a group above the Euk FSC–size diagonal at the same FSC. The shaded band is the classifier's class 12 candidate FSC window (0.8–1.75). Pages built before 28 Dec 2026 do not have it.
  - Chl:size vs GL2:GL3, which shows the Pro colour.
  - Chl pulse shape, which shows the Pro wide-pulse cut and trigger-floor debris.
  - The Syn type view, PE (GL2) vs PE (BL2), with Syn coloured by type A/B/C/D (in order of BL2 − GL2; A = lowest PUB:PEB). It shows brightness, which explains untyped events; the type edges are the dashed diagonals.
  - The Syn type A/B view, BL2 − GL2 (the excitation ratio the types are cut on) vs PE:chl, with the same colours. The type edges are the dashed vertical lines. The ratio of dim Syn is noisy, so for Syn whose BL2 or GL2 is less than `syn_typeA_min_above_floor` (2) above its floor, the type-A edge moves left by `syn_typeA_dim_slope` (0.4) per log10 of shortfall; dim events between that edge and the first edge stay type B. The type-A boundary is drawn in the type-A colour in the GL2 vs BL2 view. Pages built before 26 Nov 2026 have 10 panels and no type A/B view.
  - Since the per-file mixture (26 Nov 2026), most files are typed by a fit to the file, not by fixed edges. Both type panels then draw the positions of the types the file kept, as solid lines in the type colours, and no edges. Events whose type is not clear (code 5, ambiguous) are drawn dark grey with the untyped ones. Files with fewer than 500 typed Syn still use the edges and type-A boundary above. The side panel's "Syn typing" line says which, with the kept types and the ambiguous count.
  - Unassigned events are grey. Flagged unassigned events are coloured by flag.
  - Lines mark the trigger edges and the rules this file used.
- **Side panel.** It shows:
  - the review buttons, note, reviewer name and save line;
  - class counts (old and v2 when old classes exist);
  - why the file is unusual;
  - the QC table.
- **Unusual list.** Below the frame is every unusual file in the current view, with
  its reasons and status. Click a row to open that file.

**Keys:**

| Key | Action |
|---|---|
| ← → | Step one file |
| Shift + ← → | Step 10 files |
| n / p | Next or previous unusual file |
| Home / End | First or last file |
| o | Mark reviewed – OK |
| x | Mark problem |
| e | Mark exclude |
| ? | Mark needs another look |
| m | Type a note (Esc to leave the note box) |

Pressing a status key a second time clears that status. A URL ending in `#123` opens
file 123.

## How "unusual" is decided

Every metric is compared with the file's neighbours:

- **Neighbours** are up to 10 files on each side that have the same Pro setting and
  are within 6 hours of the file.
  - With fewer than 4 neighbours, a file gets no score for that metric. This happens
    at the start and end of the cruise and after long gaps.
- **Score:** z = (value − neighbours' median) / scale.
  - The scale is the neighbours' spread (MAD × 1.4826).
  - It is never below a minimum set for each metric. This stops tiny natural
    differences being flagged in very steady water.
- **Flagged** when |z| exceeds the threshold, 4 by default.
- **Two metrics also have fixed limits:** a catch-all Euk share or an untyped-Syn
  share above 0.25 is always flagged.
- **Gap changes:** a Euk chl gap or Syn PE gap that is found in a file but in fewer
  than 30% of its neighbours, or missing but found in more than 70%, is also a reason.

The QC metric strip draws this band, median ± z·scale. Points outside it are flagged.

**Controls.** Detection runs in the page, so changes apply immediately and don't change
the page on the NAS.

- **flag at |z| >**: raise it, to 6 say, to keep only the large jumps.
- **count gap changes (and below-gap / chl-edge pile flags) as unusual**: off by
  default.
  The gaps often switch on and off between neighbouring files with little effect on
  Syn or Euk counts, so these reasons are shown only as grey notes unless this is
  ticked. Metrics marked \* in the list below behave this way.
- **metrics that count as unusual**: one checkbox per metric, with **all** and
  **none** buttons.
  - A file flagged only by unticked metrics is no longer unusual. The reason is still
    shown, greyed, as a note.
  - None is ticked by default, so no file is unusual until you tick metrics.
  - The choice is remembered per cruise in this browser until the page is rebuilt.
    A rebuilt page starts again with none ticked.

To find the main cause on a cruise, open a few unusual files and read their side-panel
reasons. Then decide whether that metric is telling you something or just tracking
natural variation, and untick it if it isn't.

## The QC metrics

Count metrics use log10(count + 1). Cluster and reference positions are in
bead-relative log10 units: size from SSC relative to the 1 µm bead, chl from BL3 (from GL4 where BL3 saturates), and
PE from GL2. A cluster position is the median of the class's events, and is blank when
the class has too few events (50 for Syn and Euk, 20 for each crypto class).

| Metric | Min. scale | What it is | When it fires |
|---|---|---|---|
| Euk, Syn, Pro, unassigned counts | 0.12 (Pro 0.15) | Events in each class | A real patch or front; or a class taking or losing a population (check the frame) |
| detritus burst | always at 3x | Unassigned count 3 or more times the neighbours' median (`detritus_burst`; `AttuneTable` columns `Unassigned_burst_ratio` and `Detritus_burst`) | A burst of small dim particles whose upper tail reaches the small Euks, so Euk counts may be too high (e.g. EN727 25Jan2025(5) Sample(27)). Usually Euk counts are unaffected; compare the Euk count with the neighbours before excluding |
| crypto low-PE + high-PE | 0.25 | Low-PE and high-PE crypto together | As above; crypto counts are small and noisy |
| Euk with Syn, Syn on particle | 0.35 | Coincident Euk + Syn events, and Syn riding on a larger particle | Usually small numbers; worth a look when Syn counts also jump |
| Euk, PE shift (preserved) | 0.35 | Class 6: Euks whose PE channels are raised by preservation (GL2:GL3 above Syn, "PE" in step with chl; matched live samples show ordinary Euks). Counted as Euk. Blank on pages built before 26 Nov 2026 | Seen only in preserved samples. Check the frame: a tight brown group between the cryptos and the Euks |
| Syn clump | 0.35 | Class 11: Syn-type PE spectrum and Syn PE:chl, several Syn's worth of PE and chl on the Syn line, much larger than Syn (catch-all events whose neighbours were cryptos). Not in Syn counts. Blank on pages built before 27 Nov 2026 | Check the frame: grey points continuing the Syn line above the Syn cloud, beside the cryptos |
| high-SSC nano-Euk | 0.35 | Class 12: no-PE cells with the FSC and chl of ~4-6 µm Euks but 10-30x their side scatter (possible coccolithophores); own table column, not in Euk counts. Blank on pages built before 17 Dec 2026 | Check the frame: points above the Euk cloud in side scatter at small-Euk FSC and chl |
| flag: Syn-pigment particle | 0.3 | Unassigned events with Syn pigment and low chl (degraded cells, grazers, detritus) | Particle-rich water, or Syn boundary trouble |
| flag: below Euk chl gap \* | 0.3 | Unassigned events below the Euk chl gap | Follows the Euk chl gap coming and going |
| flag: chl-edge noise pile \* | 0.35 | Unassigned trigger-noise pile at the chl edge (flag 3; capped files, pre-2019). Pages built before 25 Nov 2026 call it "Pro tail" | Trigger or threshold settings changed; on EN727, set only in files without a Euk chl gap |
| flag: Pro lower bound | 0.3 | Pro-like events (no PE, chl at or above the chl trigger, no larger than Syn) in files run without Pro settings (flag 4); a lower bound for Pro | A switch between Pro and non-Pro settings, or Pro abundance changing |
| flag: Euk below chl:size cut | 0.3 | Euk-sized events left out by the file's Euk chl:size cut (flag 5) | The per-file cut moved; check the Euk population in the size vs chl panel |
| flag 10: long-pulse Euk, chain index | 0.35 | Euks (kept in class 1 or 12) whose side-scatter pulse is very long: SSC log10(A/H) more than 0.45 above the file's median for bright Euks. An index of chain-forming diatoms, not a count. Live runs only (0 in preserved runs). The side panel gives the count and the file's reference SSC A/H median. Blank on pages built before 19 Dec 2026 | A diatom bloom coming or going; or the reference median shifting (check it in the side panel) |
| catch-all Euk share of Euk | 0.04; always > 0.25 | Share of Euks added by the catch-all, which gives cell-like leftover events the class of their nearest assigned neighbours | The main rules missed part of the Euk population |
| catch-all Syn share of Syn | 0.04 | The same for Syn | Syn spread beyond the reference rules |
| untyped Syn share | 0.04; always > 0.25 | Syn-bearing events whose PE spectrum can't be typed | Dim or noisy PE, often near the trigger |
| ambiguous-type Syn share | 0.05 | Syn-bearing events no kept type claims with posterior 0.8 (per-file mixture) | Dim Syn whose ratio noise spans two types; high in summer |
| Syn cluster size, chl, PE, size spread (IQR) | 0.03, 0.08, 0.08, 0.015 | Position and size spread of the final Syn class | Syn class taking a different population (e.g. small Euks or PE particles) |
| Euk cluster size, chl | 0.06, 0.07 | Position of the final Euk class | Euk class shifted, e.g. a bloom of one size, or debris taken in |
| low-PE / high-PE crypto cluster size, chl, PE | 0.1, 0.12, 0.12 | Position of each crypto class | Crypto class shifted or split differently |
| Syn ref PE:chl, GL2:GL3, chl, size | 0.06, 0.05, 0.06, 0.06 | The Syn reference cluster the Syn rules are built from | Reference picked from another population; check the Syn type view |
| Syn PE floor | 0.08 | Lowest PE accepted as Syn, when set statistically (blank when the PE gap sets it) | Noise level or PE trigger changed |
| Euk chl gap \* | 0.08 | Chl of the gap below the Euk population (blank = no gap found) | Gap moved, or found / missing compared with neighbours |
| Syn PE gap \* | 0.08 | PE of the valley between Syn and no-PE events (blank = none) | As above |
| agreement with old classes | 0.03 | Share of events with the same class in the old (pre-v2) classification; only when old class files exist | v2 and the old gates diverge |
| laser-dropout share of Syn | 0.03 | Share of Syn recorded as split blue/green events (laser dropout: merged pairs and unpaired green parts, flags 6 and 7). Blank on pages built before 3 Dec 2026 | Laser delay or alignment trouble; Syn chl and FSC read low. In TN368 it rose to ~0.6 in the same files that failed the flow QC on SSC A/H median |
| slow flow: share of run time removed ‡ | fixed | Share of the 100 time bins where particles crossed the beams far slower than usual (median FSC A/H of fluorescent events above 3; `assign_class_v2` `slow_flow`). Handled like burst bins: events unassigned, time out of the volume. Orange in the timing panel. More than 30% slow: the file is excluded by default (the rest undercounts too). Preserved runs: measured only. Blank on pages built before 24 Dec 2026 | Flow trouble (AR29 23–29 Apr 2018). Under 30%: the rest of the run is usable as it is |
| time burst: share of run time removed ‡ | 0.02 | Share of the run's 100 equal-time bins that `assign_class_v2` called a junk burst (bins with many times the usual event rate, grown into the washout around them). Its events are unassigned and its time is taken out of the volume (AttuneTable `TimeBurst_frac`). Blank on pages built before 13 Dec 2026 | Junk passing through (a flat PE:chl band across sizes), start-of-run carryover and washout, or a burst of one cell type. Check the timing panel |
| flow QC: SSC A/H median, std † | 0.05, 0.1 | The FCSfileinfo flow QC (`flow_qc`; `QC_flowrates`): median and std of SSC-A/SSC-H for events with both above 200. Blank on pages built before 3 Dec 2026 | Slow or disturbed flow, bubbles, clogging; or laser timing (wide or split pulses) |
| flow QC: event times run backwards † | 1 | Event times that decrease (`QC_dataintegrity` < 0) | Corrupt or concatenated data |
| event record broken: share of run time lost ‡ | fixed | From one event on the record's values are offset, so times step backwards (`time_break.m`). Events after the break are unassigned and the lost run time comes out of the volume (AttuneTable `TimeBreak_frac`); more than half lost: excluded by default. Blank on pages built before 24 Dec 2026 | Written that way at acquisition (the ATX copy is identical); EN688 OTZ setting runs |

† For pages built from class files of 24 Dec 2026 on (all classifiers, SYBR runs included: slow flow there from the stained events' BL1 pulse shape), these old limits no longer apply: the per-bin slow-flow and SSC-fault tests and the record-break cut replace them (the slow-flow row also counts SSC pulse-fault bins: SSC A/H above 1.5 in at least 3 adjacent bins). For older pages: the FCSfileinfo `QC_flag` limits always make a file unusual, whatever its neighbours: SSC A/H median 1.5 or more, std 2 or more, or event times running backwards ("flow QC failed: ..."). The side panel shows the median / std and whether the file passed. These come from the FCS file itself, so they match FCSfileinfo `QC_flag`; classify does not skip files that fail it.

‡ Any time burst makes a file unusual. The last panel (timing) shows events per time bin against run time (% of acquisition) on a log scale relative to the median bin: grey bars, burst bins magenta, Euk / Syn / Pro / unassigned rates as lines, the median dashed and, for preserved runs, the start of the time gate in blue (bins cover only the gate). Tick **hide burst events** in the header (key `b`) to see the cytogram panels without the burst events (pages built after 14 Dec 2026); they are unassigned either way, so the toggle shows only what the rest of the run looks like.

Flags 4 and 5 are blank on pages built before 25 Nov 2026. Flags 6–9 (split-Syn parts)
are not shown.

SYBR (hbac) pages use their own list: bacteria, HNA, LNA, Syn, Pro, Euk and unassigned
counts, HNA fraction, the HNA/LNA cut and valley dip (dip is \*), chl and PE spillover
offsets, and core events.

The full definitions are in `review_viewer_template.html` (the `METRICS_PH` and
`METRICS_HB` lists) and `review_qc.m`.

## Review statuses and what happens to them

| Status | Meaning |
|---|---|
| reviewed – OK | Classification looks right |
| problem | Something is wrong; describe it in the note |
| exclude | The file should not be used (a bad run or instrument trouble) |
| needs another look | Undecided; come back to it |

Each row of `review_decisions.csv` holds: file, status, note, reviewer, saved (UTC) and
build (the classification run you were looking at). To read the decisions in MATLAB:

```matlab
T = review_decisions('EN727');
bad = T.file(strcmp(T.status, 'exclude'));
```

**Exclude is the final post-review flag.** `AttuneTable` keeps every row and has a
`Review_exclude` column, set to 1 for files marked exclude. The EDI tables
(`generate_attune_table_EDI_*`) and `AttuneVolTable` leave those rows out. The other
statuses and the notes are records only.

**Flow-fault and broken-record files are excluded by default.** A file with more than 30% of its run time in flow-fault bins (slow particles or the SSC pulse fault), or whose event record breaks before half the run, has no review status, counts as exclude (the page shows the reason; AttuneTable `SlowFlow_exclude`, `TimeBreak_exclude`, `Review_exclude`). The old file-level flow QC (†) sets this default only for class files from before 24 Dec 2026 (`TimeBreak_frac` NaN). Preserved runs (CHL, PE, Pro, SYBR) only report flow faults; their record-break default exclude also applies in the preserved table.

**These defaults work the same way.** A file excluded by default (as above) that has no
review status counts as exclude: the page shows "exclude (default)" and `Review_exclude`
is 1. Choosing any status (OK, problem, needs another look) overrides the default, and the
file goes back into the tables. The default is not written to `review_decisions.csv`.

- `generate_attune_table` (the table step) sets the column from `review_decisions.csv`.
- Reviews usually come after the tables are built. After reviewing a cruise, update the
  column in the existing tables (`AttuneTable`, `AttuneTable_uw_match` and
  `AttuneVolTable`), then regenerate the EDI table:

  ```matlab
  apply_review_excludes("AR92")
  generate_attune_table_EDI_one_cruise('\\sosiknas1\Lab_data\Attune\cruise_data\20250814_AR92\bead_calibrated\')
  ```

Rebuilding the page keeps earlier decisions; each one shows the build it was made on.
`archive_cruise_outputs` carries the decisions into a new `bead_calibrated` only with
`CarryReview=true`.

## The bead review

`bead_calibrated\bead_review\index.html` shows the cruise's FCB bead runs, or, for
cruises without FCB beads (EN608 to EN627), the performance tests transferred to
FCB-equivalent peaks. It shows:

- bead peaks through the cruise, as a voltage-corrected offset or as detector voltage;
- each run's histograms;
- QC flags.

It opens and saves the same way as the class review. Decisions go to
`bead_calibrated\bead_review_decisions.csv`. The folder check reads the cruise from the
bead review page in the chosen folder, `bead_review\bead_review_data.js`, instead of
looking for class files.

Unlike class review decisions, **bead exclusions are applied**. `load_beadstat` skips
bead runs or tests marked exclude, so the classify and volume steps no longer use them.
Rerun from classify after changing an exclusion:

```matlab
process_cruise("AR29", Steps=["classify" "volume" "table" "metadata"])
```

`archive_cruise_outputs` always carries the bead decisions forward.

### Marking the bead review complete

When you've finished a cruise's bead review, click **mark review complete** at the
top right of the page. This works the same for live samples and for preserved
samples (`preserved\bead_calibrated\bead_review\`). It saves one row in the
decisions file (`file` = `__review_complete__`) with your name and the time. If
unusual runs have no status yet, the page asks before marking.

The review counts as complete only while nothing has changed since. It reverts to
not complete if:

- a run decision is changed afterwards, or
- the bead table is rebuilt (new `beadstat.mat`).

In either case the page says why, and you mark it complete again. **reopen** clears
the mark.

`process_cruise` checks this whenever it runs classify or volume. It prints
`bead review complete (name, date)`, or warns
(`process_cruise:bead_review_incomplete`) with the reason and the page to open.
To check from MATLAB:

```matlab
bead_review_status('\\sosiknas1\lab_data\Attune\cruise_data\20250814_AR92\bead_calibrated')
```
