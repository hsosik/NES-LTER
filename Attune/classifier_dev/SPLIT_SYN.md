# Split Syn (laser dropout) and green-laser loss

How the Attune sometimes records one *Synechococcus* as two events, where it has happened,
and what `assign_class_v2` does about it, before and after the Aug 2019 filter change.
Green-laser signal loss (step 27) looks similar and is covered at the end.
Code: top of `assign_class_v2.m`; settings in `classifier_config.m` (`cfg.sig.noblue_*`,
`nogreen_*`, `dropout_*`, `merge_*`, `split_*`, `greenloss`). Rules summary: `CLASSIFIER_RULES.md`
rule 1 and flags 6–9.

## What a split looks like

One Syn becomes two consecutive events with the same `Time` stamp:

- **blue part**: FSC, SSC and blue-laser channels (chl BL3, PE under blue BL2), no green-laser
  signal. On its own it reads as a Euk (chl with no green PE).
- **green part**: green-laser channels only (PE under green, no SSC or chl pulse). On its own it is a
  tiny chl-poor cluster below the chl trigger, which v2 may name Syn or use as the Syn reference.

Unhandled, a split file has too many Euks, and its Syn count, size and chl are off. In EN661 that was
+34% Euk with the old classes and +51% with v2, compared with neighbouring files. 91–98% of
green-only Syn came straight after a blue-only Syn-like event; by chance that would be 6–12%.

## Episodes found

| Cruise | Layout | When | Files with a split (merged) | Notes |
|---|---|---|---|---|
| EN661 | current | 5 Feb 17:35 – 7 Feb 00:55 2021 | 130 (83 of 86 in that window) | `#LASER2DELAY` 305 (309 before and after), flow ~6% slow (SSC-A/H 1.18 vs 1.11); QC_flag still passes |
| EN649 | current | 02Feb i Sample(47) | single file | |
| EN668 | current | 18Jul c(1) Sample(5) | single file | |
| EN657 | current | 15Oct2020(4) Sample(47), 16Oct2020(3) Sample(27) | found in a 1-in-32 scan | ~24,000 and ~9,000 pairs |
| HRS2303 | current | 04May2023(4) Sample(19) | found in a 1-in-32 scan | ~3,000 pairs, 91% of blue parts paired |
| AR66B | current | 28Apr2022(3) Sample(1), Sample(33) | found in a 1-in-32 scan | 29 and 67 pairs, 78–91% paired |
| HRS2609 | current | altForPro 15Aug2026(14) Euk(12) | found in a 1-in-32 scan | 51 pairs, 89% paired |
| EN617 | v2019 | 20Jul2018A Sample(51), 23Jul2018A Sample(23), 24Jul2018A Sample(228) | 3 | single files; `#LASER2DELAY` unchanged (329), flow 200 |
| AR28B | v2019 | mainly 9–10 Apr 2018 | 262 | tens to ~100 pairs per file |
| AR29 | v2019 | 16–17 Apr and 22–28 Apr 2018 | 1,014 | chronic, low rate: 10–70 pairs per file, 60–80% of blue parts paired; grazer/dilution runs too |
| RB1904 | v2019 | 12–19 May 2019 | 27 | up to ~10,000 pairs per file (18–19 May) |
| TN368 | v2019 | 6–17 Jul 2019 | 16 | PE-triggered; ordinary Syn often pass the green-part test |
| EN608, EN627, AR34B, AR31A | v2019 | | 5, 8, 6, 2 | |
| EN644 | v2019 | dockside filter-change runs only | 10 | not underway samples |

File counts are for the pre-2019 handling below (survey 15 Dec 2026, every file in
FCSfileinfo). Check `#LASER1DELAY` / `#LASER2DELAY` in the FCS header when a new split cluster appears.
Only EN661 shows a delay setting change so far.

## How it is handled (all layouts)

Before features are computed, on raw (log10) file values:

1. **Blue part:** BL2-A > `nogreen_min_BL2` (3.5), BL2 − BL3 > `nogreen_min_BL2BL3` (Syn-like PE:chl
   under blue), PE under green − BL2 < −`noblue_min_GL2BL2` (1.5), PE width < `nogreen_max_GL2W`.
2. **Pair:** a blue part followed within `dropout_pair_dt` Time units by an event (not itself a blue
   part) with PE under green − BL2 > `merge_min_GL2BL2` and PE under green > `split_min_GL2`.
3. **Merge**, only in files with at least `dropout_min_split` (20) pairs: the green part's GL columns
   are copied into the blue part's row (classified as usual), and the green row is flagged 6. Elsewhere
   the tests caught real Syn under other PE gains (AR92, HRS2609), and preserved runs had blue-only
   events with no green parts.
4. Then remaining green parts and blue parts stay out of every rule:
   - flag 6: merged green part (not counted)
   - flag 7: unpaired green part with a Syn spectrum (its own Syn count in the live AttuneTable: Syn
     total = class 2 + flag 7)
   - flag 8: unpaired blue part (not counted)
   - flag 9: other unpaired green part (not counted)

QC: `info.n_split_pairs`, `n_merged`, `n_unpaired_blue`, `dropout_frac_syn` = (merged + flag 7) /
(Syn + flag 7) (the "laser-dropout share of Syn" on cruise review pages). Where it is high, Syn chl and
FSC read low: merged blue parts are ~23% and ~44% below whole Syn, SSC within ~7%.

## Before Aug 2019 (layout `v2019`)

Three things in the step above do not carry over to pre-2019 files (EN608 – TN368, and the EN644
dockside runs before the filter change):

- **PE channel.** PE under green was file GL1 (575/36). File GL2 was 620/15 (`attune_config`). The
  tests read 'GL2-A' by name. Whole Syn are also bright at 620 nm, so pair counts change little, but in
  TN368 FCB bead-check runs beads passed as blue parts. That caused 19 false green-loss detections and
  ~58 false merges.
- **BL2 floor.** 3.5 was set on EN661 and AR98A, whose Syn sit at raw BL2-A ~4.0. Pre-2019 Syn sit at
  ~2.3–2.9 (EN617 ~2.5). At 3.5, EN617 24Jul2018A Sample(228) had only 223 of ~3,000 blue parts pass.
  That still gave 144 pairs, enough to merge, but ~2,800 unpaired blue parts went to Euk: Euk 4,936
  against ~2,100 in neighbouring files.
- **Chance pairs.** With a lower floor, dense files (RB1904, TN368: 100,000+ events, almost every next
  event within 1 Time unit) reach 20 pairs by chance. Real splits pair 50–90% of blue parts. Chance
  pairs are 5–45%: RB1904 is cleanly bimodal, and TN368 runs to 0.45. The current code already merges
  on chance pairs in 179 AR29 files (23–25 Apr, ~10% of blue parts paired) and in TN368 bead-check runs.
- **PE-triggered runs.** In TN368 (trigger includes PE) many ordinary Syn are dim under blue and pass the
  green-part test. Once a file merges, they are all flagged as unpaired green parts: 26,000–47,000 Syn
  per file in six 10–14 Jul 2019 files with only 22–151 pairs.

**Handling (`cfg.sig.split_v2019`, pre-2019 layout only; live from v2 2026-12-15b):**

- PE under green is read from the file parameter of physical GL2 (`ref.chan`: GL1 before Aug 2019).
- The blue-part BL2 floor is `BL2_below_syn` (0.2) below the median raw BL2-A of the file's green-PE
  Syn, when that is below 3.5.
- Merge only when pairs are at least 20, at least `min_pair_frac` (0.5) of the blue parts, and the green
  parts are at most `max_green_per_pair` (20) times the pairs (real splits 0.4–8; the six TN368 files
  235–1,770; also stops one EN627 bead check and one EN644 dockside run).
- Current-layout files (EN644 underway on, EN661, AR98A, preserved runs) are unchanged by construction.

Effect of the pre-2019 handling (compared with v2 2026-12-15a):

- **EN617, the three split files (neighbouring files identical before and after):**

  | File | Pairs | Euk | Syn (class 2) | Syn + flag 7 | Neighbours: Euk, Syn |
  |---|---|---|---|---|---|
  | 24Jul2018A Sample(228) | 144 → 2,572 | 4,936 → 3,003 | 6,545 → 7,178 | 10,195 → 10,072 | ~2,140, ~10,120 |
  | 20Jul2018A Sample(51) | 679 → 12,053 | 17,306 → 13,682 | 12,619 → 27,217 | 43,320 → 42,912 | ~15,650, ~45,500 |
  | 23Jul2018A Sample(23) | 1,337 → 1,606 | 2,231 → 2,012 | 5,060 → 5,259 | 7,836 → 8,014 | ~1,040, ~8,000 |

  Some Euk excess is left in 228 and 23 (blue parts below the floor). Sample(51) ends ~12% below its
  neighbours.
- **RB1904 18–19 May split files:** Euk −4,200 to −8,400 per file (e.g. 18May2019l Sample(36): Euk
  26,168 → 17,897, Syn +3,150, pairs 2,630 → 8,055).
- **Files newly merged (AR28B, AR29 sample):** Euk −10 to −250, Syn +10 to +240 per file.
- **Files whose chance-pair merge is dropped** (AR29 23Apr2018A/C, 25Apr2018A; AR28B 10Apr2018C):
  the flagged pseudo-parts go back into the rules, unassigned −100 to −900 per file.
- **TN368:** the six PE-triggered files and 11July2019a Sample(1) are unchanged; the bead-check runs
  lose their false merges. Real split files (e.g. 17July2019f Sample(21): Euk 4,180 → 2,901) change.
- **Everything else:** files with no merge before or after are identical by construction (20 random
  EN617 files checked). AR98A green-loss files and EN661 split files are identical (current layout).

## Splits during slow flow (AR29, Dec 2026)

In AR29 23–29 Apr 2018 many green parts came 2–4 Time units after their blue part, often with other
events in between, so they were not same-stamp neighbours and nothing merged (23Apr2018A
Sample(121): 98 of 1,055 blue parts paired). Those files were in slow flow: every pulse 10–20× wider
(Syn FSC-W 300–430 against 30–45, SSC A/H ~14 against ~1.1), so the time between the blue and green
beams stretched past the event window. The events in between were mostly the file's trigger-level
background (89%, the same share as in the whole file), whole particles no more often than by chance.
The "chance pairs" in AR29 23–25 Apr noted above were these.

A lagged pairing rule (nearest later green part within a few events, checked against the reverse
order) was tried and dropped (23 Dec 2026): slow-flow bins are now left out altogether
(`slow_flow`, CLASSIFIER_RULES rule 1), since volume, size and Syn ratios are off there too, and
at normal flow the rule only added ~22 pairs per file in 163 AR29/AR28B files, too close to the
20-pair minimum to trust. Same-stamp splits are mostly not slow flow: 976 of 1,014 merged AR29
files and 259 of 262 AR28B files have no slow bin.

### Known residual: mid-pulse halves in AR29 23Apr2018A (left as is, 24 Dec 2026)

In AR29 23Apr2018A Sample(88)–(112) (and possibly S125, 25Apr2018A S60, Dilution11 27Apr C144
Micro10D1), where same-stamp splits are heavy (51–1,723 pairs per file), some cells were cut in the
middle of the pulse. The green half keeps full PE (raw PE-G ~3.8) but carries a tail of the blue
signals (BL2 ~2.5 against ~3.4 for Syn, chl ~2.0 against ~3.1, SSC ~1.3 against ~2.1). Its raw
PE-G − BL2 (~1.3) misses the green-part test (1.5), so it stays Syn and types as A, pinned at the
type-A window edge (BL2−GL2 below −0.9). About half are 2–4 Time units after their blue half, so
same-stamp pairing can't catch them; their blue halves are partly flag 8, the rest (57–85 per file)
count as Euk.

- **Size:** 4–10% of Syn per file (2,192 events, ~2.3% of Syn in AR29 split files); Syn type and
  size wrong for those, Syn count about right; Euk +0.6–0.8%.
- **Elsewhere:** none. Scan of 413 split files (pairs ≥ 20 or dropout share > 0.05) against 1,508
  controls: controls' Syn below BL2−GL2 −0.9 median 0, 99th percentile 1.5%; EN661 1 event in
  99,902 Syn; AR66B none.
- **Decision:** left as is and documented (user call 24 Dec 2026). A rule for one hour of one
  cruise was not worth the risk; the files are listed here for anyone using AR29 Syn types.
- **If it is addressed later:** in files that merged same-stamp pairs, flag Syn with feature
  BL2−GL2 below about −0.9 (beyond every type window; type A's edge is −0.71) as unpaired green parts
  (flag 7): they stay in the Syn total but leave typing and sizing. Check first that controls stay
  near zero (99th percentile 1.5% now) and that no real Syn sit there in split files. This leaves the
  extra Euks from their blue halves; catching those would need pairing at 2–4 Time units, which the
  lagged rule above tried and was dropped for. Scan scripts: `midcount.m`/`midsum.m` (session
  scratch, not kept); rerun from `class_meta.n_split_pairs` and `dropout_frac_syn` in the class files.

## Current layout: the 3.5 floor stays (checked 15 Dec 2026)

**EN644 19Aug2019a/b is not a split.** These files have ~1,100 events per file with PE under green
(raw GL2-A > 3) and no blue signal (BL2-A, BL3-A < 1), against ~7 from 20 Aug on. They are the PE
trigger band. 19Aug2019a, 19Aug2019b and 19Aug2019_test Sample(2)–(4) were run with the GL2 trigger
at 900 and GL2 at 420 V; from 20 Aug 18:20 on the trigger was 300 and GL2 360 V. The events sit 0.13
log above the 900 threshold (GL2-H). On 20 Aug the same band sits ~0.06 above 300, at raw ~2.5,
below the raw-3 cut used to count them.

- **No blue parts:** 0–4 blue-only Syn-like events per file (no BL2 floor). The event before one of
  these is a whole Syn, with the same Time stamp at the file's base rate (0.22–0.38 against
  0.19–0.34). A Syn-relative floor finds only 10–33 pairs per file, all by chance.
- **Settings unchanged otherwise:** `#LASER1DELAY` 1100, `#LASER2DELAY` 310 (312–313 later in
  EN644), ASF, width threshold and flow as in neighbouring files; Syn pulse widths normal.
- **Classes (v2):** ~43% class 0 flag 2 (below the Euk chl gap), ~40% other class 0, ~15% Syn.
  The Syn are whole Syn (SSC and BL3-H present) whose BL2-A and BL3-A read zero; 20 Aug has ~6 per
  file of the same kind.
- **No Euk excess:** 19Aug2019_test Sample(6)–(10), run straight after 19Aug2019b with GL2
  trigger 700/300/100 and 360/320 V, give the same Euk concentration as the end of 19Aug2019b. The
  drop on 20 Aug is new water.

A GL2 trigger of 600 or more is routine from AT46 (2022) on (mostly 2000), so a count of PE-only
events follows the trigger setting, not splits.

**No current-layout split is missed.** A scan of every 32nd live current-layout file (3,128 files,
EN644 – AR104) compared the 3.5 floor with a Syn-relative one (0.2 below the file's Syn median
BL2-A). Every real split already merges at 3.5 (EN661, and the EN657, HRS2303, AR66B and HRS2609
files added to the episode table). The 14 files that reach 20 pairs only with the lower floor are
dense EN668 (16–21 Jul 2021) and EN685 (13 and 17 Jul 2022) files where only 4–10% of blue parts
pair: chance pairs. A lower floor here would need the pre-2019 pair-fraction guard and would gain
nothing.

**Syn with zero area are not split parts.** Attune -A values are baseline-subtracted, so short, dim
pulses (BL3-W ~5–8, against 30–70 for Syn) read A = 0 while the height is recorded. Among Syn these
are dim-chl Syn below the chl trigger (BL3-H ~1.8 raw log10, trigger 2.48) that PE triggered. With
BL2-A and BL3-A at zero they can look green-only in raw-area counts, as ~15% of the EN644 19Aug
events did.

- **How common:** in 354 live current-layout files (EN644 – AR104), 17,832 of 4.1 million events
  in the Syn cloud on heights (0.4%) have BL3-A zero, mostly in EN687, EN668, EN706 and EN685.
  99% are class 2; 176 are unassigned.
- **No effect on classes:** v2 classifies on heights, cell volume comes from SSC-H, and Syn typing
  reads no area columns. Only `BL3_AH` and the raw-area split step above read areas. EN687
  31Jul2022(6) Sample(40) and 31Jul2022(1) Sample(34), rerun with every zero area filled from the
  height (times the file's median A/H), change no event's class.

## Cell size in split files matches the files around them (checked 15 Dec 2026)

v2 2026-12-15b classes and `volume_file` volumes were compared, file by file, with nearby files that have
no merge. That covered 2,134 files: EN661 5–7 Feb 2021, AR28B 9–11 Apr, AR29 16–30 Apr, every TN368 and
RB1904 split file and the 3 EN617 split files, each with files on both sides.

- **Episodes that pass flow QC (EN661, AR28B, AR29):** Syn size and chl carry on the neighbours' trend
  with no step.
  - Merged Syn against ordinary Syn in the same file: log volume −0.015 (EN661) and +0.03 (AR28B, AR29);
    SSC within 0.02; chl −0.09 (EN661) and ~0 (AR28B, AR29).
  - Dropping the merged Syn moves a file's Syn median by 0.01 or less.
- **Sporadic split files (EN617 ×3, TN368 ×16, RB1904 ×27):** all fail the flow QC (QC_flag 0, flow-rate
  ratio 2.6–3.2 against ~1.1–1.3). The whole file is shifted (ordinary Syn +0.27 log volume), so this is
  the flow fault, not the merge. These files are excluded by default.
- **Unpaired green parts (flag 7):** with no SSC pulse, their volume is noise, and they are not in Syn
  biovolume (Syn count and biovolume are class 2 only). Syn total (class 2 + flag 7) with class 2
  biovolume undercounts Syn biovolume by the flag 7 share: ~2% in the episodes that pass QC.
- **Euk:** events like blue parts are 0.2–0.6% of Euk in EN661, AR28B and AR29 split files and do not
  move the Euk median or 10th percentile. Smaller Euks in the AR28B and AR29 split stretches are the
  water. EN617 Sample(228) (fails QC) still has ~900 Syn-sized Euks: the leftover blue parts below the
  floor.
- **Chance-pair merges dropped by the pair-fraction guard (AR29 23–26 Apr):** non-merged files can have
  many green-only events in class 2. In 23Apr2018A Sample(132) they are 73% of class 2, and the Syn
  median log volume is −0.33 with them against 0.07 without them. All 40 such files that were sampled
  fail the flow QC.
- **Not a split, found on the way:** AR28B 09Apr2018A_Group_day0_Sample (the first sample 12 min after
  a bead run) and 13Apr2018A Sample(116)/(117) have no real Syn. Bright, bead-like particles (log volume
  2.6–2.8) were named Syn there, because Syn has no upper size limit by design. These files are excluded
  in the AR28B class review.

## Green-laser signal loss (step 27) is different

AR98A 7 Nov 2025 00:35–02:43 UTC (6Nov2025_alt_Pro(13) Sample(77)–(114)) and AR104 23–24 Oct 2026:
many Syn lost every green-laser signal (GL1–GL4) but kept SSC, chl and PE under blue, with no green
partner event (only ~22–26 pairs, against thousands of blue-only events). Detected per file
(`sig.greenloss`: at least `min_n` blue parts, `min_frac`–`max_frac` of blue parts + green-PE Syn,
pairs < `max_pair_frac` of blue parts, blue-part median SSC and chl within `max_med_diff` of the Syn).
At the end, blue parts that are Syn on the blue-laser features become Syn (class 2, Syn type 9).

**Telling them apart:** a split file has green-only events, about as many as the paired blue parts
(EN617 228: 2,066, against 3 in the file before it). A green-loss file has blue-only Syn and no extra
green-only events. With the PE channel read correctly, the step-27 test fires on no pre-2019 file (the
19 TN368 detections were bead-check runs and one sample, 11July2019a Sample(1)).
