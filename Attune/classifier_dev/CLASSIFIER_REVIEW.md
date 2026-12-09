# Classifier review: findings (commit caf0118, 28 Nov 2026)

Read-only review of `assign_class_v2.m`, `discrete/assign_class_discrete.m`, `discrete/assign_class_hbac.m`, both configs and every downstream use of class codes. Five reviewers read the code. Findings marked ✔ were checked against the code in the main session; the rest are as reported, with line numbers at caf0118. Nothing has been changed.

Class codes: 0 unassigned, 1 Euk, 2 Syn, 3 dim crypto, 4 bright crypto, 5 Euk with Syn, 6 Euk with PE raised by preservation, 7 Pro, 8 Syn on particle, 9 bacteria (SYBR), 10 low-chl Euk-like, 11 Syn clump.

## The pattern behind most of the problems

A class can be reached by several routes: the GMM components and main rules, Syn-check rejects re-checked as Euk (L554-555), the PE-euk step (L709), the catch-all (L1117-1256), later post-steps, and, for preserved runs, the discrete wrapper. Each rule was added to the route where a problem was seen. The catch-all claims (L1120-1122, L1244-1245) that events "meet that class's own rules", but it repeats only some of them, and the wrapper changes classes without the checks or labels v2 applies. The only check that covers every route is the Euk-with-Syn PE floor, which runs once after all routes.

## 1. Classification bugs (change classes now)

### Catch-all (v2 L1117-1256)

| | Finding | Effect |
|---|---|---|
| ✔ | Crypto (3/4) and Euk with Syn (5) never need PE: no `has_pe`, no spill floor `pe_big`, no `GL2 > pe_min` | No-PE events with crypto or class-5 neighbours become crypto / Euk with Syn. The class-5 PE floor (L1270) catches part of it, only with ≥50 Syn |
| | Crypto spectrum test is looser: `dBc < crypto_dB_cut`; the main path needs `dB_low` (L747) unless PE > 10 Syn | Events the main path would call 5 become crypto |
| | Euk with Syn has no spectrum test (main: Syn GL2:GL3 range or non-crypto BL2:GL3) | Crypto-spectrum events with class-5 neighbours stay 5 |
| ✔ | Syn has no GL2:GL3 spectrum test (main L425) and no Syn-relative detritus test (L356-360) | Non-Syn-spectrum events become Syn; `pe_catchall_syn_min_chlSSC` in the discrete wrapper patches part of it for PE runs |
| ✔ | Syn clumps (11): `ok(clumpz) = ...` (L1248) overwrites `ok`, so clumps skip the size > Syn + 0.6 and detritus tests; nothing checks "several Syn's worth" of PE and chl | Clumps can be small or detrital |
| ✔ | Class 6 is in the reference set but `ok` (initialised false, L1150) is never set for it | Events whose neighbours are class 6 always stay unassigned |
| | Euk (1) has the Euk chl:size and Euk-line floors only with ≥50 Euks (L1160); no PE-euk test | Few-Euk files: no chl cut; PE-euk-like events stay Euk |
| | `mode` ties go to the lowest class number (L1145) | Ties lean to Euk |
| | Class 8 via the catch-all is dead: every class-0 event passing `synpart_rule` was set to 8 at L1110 | Cleanup |

### Main path (v2 L1-1116)

| | Finding | Effect |
|---|---|---|
| ✔ | `pe_big` in the spill-fit branch (L695) drops `has_pe`, and `class(pe_euk) = 3` (L709) has no `has_chl` gate and overwrites any class | Split-Syn parts, pile events, events below the chl minimum, and checked Syn / Pro can become crypto |
| ✔ | Files with no Syn: only `syn_PEchl` and `syn_size` get defaults (L390); `syn_BL3`, `syn_GL2GL3` stay NaN | `PEs` is all NaN, so every crypto in such a file is bright (4) |
| ✔ | `euk_back` (L533) has no `~pile_ev` | Pile events in a detritus component can return as Euk |
| | Euks added at L513 (3 → 1) and L555 (Syn rejects) skip earlier Euk cuts (size, Pro-like, pile, chl:size) | Small, dim, no-PE events become Euk |
| ✔ | Low-chl Euk-with-Syn check (L1038) and the class-6 cluster test (L1062) sit inside `if any(pe3)` | Class 5 from L554 is never checked in files without crypto; catch-all class 5 is never tested for class 6 |
| | `nogreen` is excluded from `has_chl` but not `has_pe` (L110), against the comment "left out of every rule" | Split-Syn parts can enter PE rules |

### Preserved wrapper (`assign_class_discrete`)

| | Finding | Effect |
|---|---|---|
| ✔ | `info.flag` and `info.syn_type` are never updated after the wrapper changes classes (no reference to either in the file) | Unassigned Syn keep a Syn type; new Pro / Euk keep v2 flags 2-3; Euks cut by the wrapper's chl:size cut get no flag 5 (always 0 in preserved runs) |
| ✔ | Pro-like Euk restore (D:156) restores every `euk_prolike` event that was Euk after the Syn check | Also restores Euks v2 removed for size, chl:size, pile or chl gap |
| | Wrapper-made Pro (steps D:69-145) skip v2's Pro GL2 ceiling (L618); steps 4-6 have no PE test | PE-bearing events can become Pro |
| ✔ | `cryptokeep` (D:226-242) always gives 3, uses GL2:GL3 only, and overwrites any class not 3-6 (2, 7, 8, 10, 11) | Skips v2's dim/bright split and BL2:GL3 rule |
| ✔ | Pro runs set `detritus_max_chlSSC` to 0.04 for the whole v2 call (D:45), not just Pro | Every class's detritus cut is looser in Pro runs |

### SYBR runs (`assign_class_hbac`)

- Pro (H:159) has no no-PE test; size is `SSC`, not the GL1-merged `size`; `rng(1)` is hard-coded.
- No crypto / Euk with Syn classes: PE euks between the SYBR spectrum and Syn colour stay 0, so hbac Euk is not comparable with phyto Euk.

## 2. Flags and order of the last steps (v2)

- Syn typing (L1471-1504) runs before split-Syn parts are set to 0 (L1534): those can keep a `syn_type`.
- ✔ Flag 3 from the Pro-in-Euk-run pile (L1526) has no `fl == 0` guard and overwrites flags 1, 2, 4, 5.
- Flag 4 is set before flag 5 (L1523, L1525), so Euks removed by the chl:size cut that are small and no-PE get flag 4.
- Syn typing covers classes 2, 5, 8 but not 11.
- Pro in Euk runs (L1320-1341) gives class 7 without the Pro GL2 ceiling and considers split-Syn parts.

## 3. Reference values used after events moved

| Value | Set | Events move | Used |
|---|---|---|---|
| Syn reference `syn_PEchl`, `syn_BL3`, `syn_size` | L483-484 | L709 (2 → 3), L1111 (2 → 8), L1115 (2 → 0) | L670, 700, 782, 1102, catch-all |
| Syn spectrum cut `dB_cut` | L660 and again L731 | L709 | an event can enter `pe_euk` on the first and fail `loose` on the second |
| Euk chl-size line | `be` L543 and `b` L1039 | L555, L603, L709 | same threshold on two different lines; `R.euk_line` uses `be` |
| Euk medians | L546, L611, L467 | PE euks leave class 1 only at L709 | taken while class 1 still holds PE euks |
| `euk_cut` / `ccut` | L527 | Euks added at L534, L555, cut at L603 | catch-all L1125 |

## 4. Downstream class-code lists

| | Where | Problem |
|---|---|---|
| ✔ | `review_viewer_template.html:118` (`CK`) | Class toggles and the Counts table leave out 6, 10, 11 |
| ✔ | `get_cruise_voldists_fromEDItable2.m:258,264` | Euk volume distribution is class 1 only, not 1 + 6 |
| | `preserved/preserved_table.m:117-127` | Class 10 in no group; size caps differ between Euk groups; Syn types for class 2 only |
| ✔ | `generate_attune_table_EDI_*.m` | Syn total leaves out flag 7 (unpaired green part), unlike `generate_attune_table` |
| ✔ | `make_movieframe_*.m` | Classes 8, 10, 11 never drawn; class 6 points only |
| | Scoring (`score_discrete`, `holdout_score`, `holdout_review`, `live_holdout_score`, `score_agreement`) | Class 11 (and 10 live) not reported; class 5 scored as PE euk although tables count it in neither Euk nor PE euk |
| ✔ | `review_config` / `review_qc` / `review_frame` | Flags 6-9 not shown or counted |
| ✔ | `process_cruise.m` `class_codes` and v2 header | Say class 8 "count with Syn abundance"; nothing does |

Proposed: one `class_scheme.m` at the Attune root (codes, names, colours, `in_euk`, `in_syn_total`, `in_pe_euk`, score group, flags, syn/bact types) read by all of these, with a test that every code the classifiers return is in it.

## 5. Settings

- Off in both configs, with code behind them (~200 lines): `crypto_split_method` 'gmm' branch (L963-1034, unused since preserved moved to 'gmm2d'), `crypto_red_valley`, `crypto_sat_follow`, `crypto_spec_mix`, `euksyn_max_syn_PE_prc`, the undefined `syn_PE_noise_*` block.
- Read but never defined (silent fallbacks): `cfg.seed`, `syn_PE_noise_*`, `lp_comp_take_prolike`, `lp_sib_after_large`, `lp_fit_above_floor`; `edge_pro_*` in old scripts that would now error.
- Never read: `cfg.preserved`.
- Duplicated: the Euk chl:size cut is coded twice (v2 L1380-1431, wrapper D:243-267; only v2 has the pile gate) with values repeated in both configs; the Syn tolerance window ×3; the crypto spectral cut ×3; `syn_PEchl_tol` has six roles; `crypto_min_PE_above_syn` two; the +0.06 preservation shift set twice.
- Hard-coded: the minimum count 50 (about 15 places; the wrapper uses 20), `floor.SSC + 0.1`, `edge.BL3 - 0.05`, KDE bandwidths.

## 6. Comments and README that disagree with the code

- 'gmm' said to be the preserved split (`classifier_config.m:79`, v2 L797); preserved uses 'gmm2d'.
- Low-chl Euk with Syn said to go to 8 (`classifier_config.m:115`, v2 L1035, README:263); setting is 0 (unassigned).
- v2 and `process_cruise` headers miss classes 6, 9, 10 and flags 5-9.
- `generate_attune_table.m:15` says class 6 is preserved-only; v2 can assign it live.
- README:495 `crypto_mix.alpha` description; README:490 vs config 0.05/0.09; README:881 names removed `pro_pick_*`.
- `discrete_config` comments: DC:23 (Euk mode), DC:111 stray comment, misplaced continuation comments.

## Proposed order of work

Each step is one commit with a `classifier_baseline_diff` against the caf0118 baseline, so every class change is either intended or caught.

1. **One check per class for every route.** A function per class with that class's defining conditions (PE, spectrum, size relative to Syn, chl:size, chl relative to the Euk line, ...), applied to every event that gets the class from any route: main rules, Syn-reject re-check, PE-euk step, catch-all, post-steps and wrapper. The catch-all then only proposes a class. This fixes most of §1 by construction.
2. **Recompute labels after the wrapper.** Move flag and Syn-type assignment into a function that the wrapper calls again after it changes classes; fix the flag order (§2).
3. **Main-path bugs** not covered by 1: `pe_big`/`has_pe`, no-Syn defaults, `euk_back` pile gate, the `if any(pe3)` nesting, the Euk restore in the wrapper, `cryptokeep`.
   - **Bright cryptos with Syn-level PE:chl (added 29 Nov):** the PE-euk spectrum route needs PE:chl below the Syn median unless GL2 saturates (`spec_ok`, `peeuk_spec_PEchl_below_syn` = 0; added against Syn-like events in mixed-spectrum summer files, HRS2609 17Aug(11)). Before step 1 the catch-all put such events back as bright crypto; after step 1 they stay unassigned (1,120 crypto → 0 in the live held-out runs, 659 of them old-class crypto). In AR95 and AR82A they have a clearly crypto-type spectrum (dB −0.45 to −0.66 against a cut of −0.30), PE ~15–25× a Syn, and size 1.2–1.5 log above Syn. Candidate rule: a crypto-type spectrum may enter with Syn-level PE:chl when PE is several Syn's worth (Syn on a particle carries ~1 Syn of PE; Syn clumps have a Syn-type spectrum). Score against the hand gates (preserved 4 → 0 in step 1: 278 hand Euk, 96 none, 17 PE euk) and the old classes before adopting.
   - **Syn GL2:GL3 window and detritus test (added 29 Nov):** the main Syn check applies both; the catch-all did not before step 1. Under the step-1 Syn rule, catch-all Syn that fail them stay unassigned, and in some preserved PE runs most of these are hand Syn: EN644 C05N15, 402 of 522 (421 fail GL2:GL3, window 0.12–0.47, their median 0.09); MVCO MV432N04, 239 of 351 (229 fail the detritus test, 125 GL2:GL3, their GL2:GL3 median 0.56, window 0.05–0.50). Check whether the window (Syn component range ± `syn_GL2GL3_tol`) and the detritus cut (`detritus_max_chlSSC` with the Syn-relative cut) are too tight for all routes, not only the catch-all. The hand gates can be imperfect for dim signals (faint Syn near the triggers and the detritus edge, where GL2:GL3 is noisy), so weigh them with the old classes and the event plots rather than as truth; check how many of the hand Syn sit near the GL2/BL3 trigger edges. The live held-out runs lose catch-all Syn the same way: in the 16 runs with 40 or more, 1,046 of 1,104 fail the GL2:GL3 window and 58 the detritus test (954 old-class Syn).
   - **Large-Pro group fit (added 29 Nov):** the wrapper's large-Pro fit (`large_pro`, 1–3 groups in [chl:size, GL2:GL3]) is sensitive to a few events in its pool. In EN706 C20N16 CHL pro, 6 catch-all events with Syn PE, left unassigned by the step-1 Syn size cap, entered the pool through `after_syncheck` and moved the fit from 1,070 to 490 Pro (separation 3.3 → 5.8). The hand gates have no Pro in that run, so the change went their way, but the pool should take no-PE events only, as its other addition does (`PEchl < pe_min_PEchl`). Tried in step 1: it also drops 429 other PE events from that pool, so score it across the Pro runs first.
   - **SYBR PE euks:** looked at in step 3 and left unassigned (see Decisions, 29 Nov).
4. **References after moves** (§3): recompute the Syn and Euk references after the steps that move events, or compute them once from a stable set. Check the two fragile live runs in the step-3 results (EN661 06Feb2021(5) Sample(5), HRS2303 2May2023(2) Sample(13)): the Syn size reference with few Syn, and the Euk chl:size pile gate.
5. **`class_scheme.m`** and the downstream lists (§4).
6. **Settings cleanup** (§5): remove dead switches and code, define every setting, one Euk chl:size cut.
7. **Docs** (§6) and a short `CLASSIFIER_RULES.md` describing each class as it stands.

Decisions:
- **Class 5 and cryptos downstream (decided 28 Nov):** keep class 5 separate, and dim and bright crypto separate, in AttuneTable and the EDI tables. AttuneTable already has separate `Crypto_dim`, `Crypto_bright` and `Euk_with_Syn` columns; the EDI builders now add `cryptodim_*`, `cryptobright_*` and `euk_with_syn_*` (cells, biovolume and carbon per ml). Scoring against hand gates still pools 3, 4 and 5 as PE euk, because the hand gates have only that group.
- **Class 8 (decided 28 Nov):** kept separate in AttuneTable (`SynPart` count) and left out of the EDI tables and Syn totals, as the code already does. The v2 header and the `process_cruise` class-code notes no longer say it counts with Syn.
- **Movie step (decided 28 Nov):** removed; the review pages replace it.
- **Switches that are off (decided 28 Nov):** remove their code and settings in step 6. Keep a list, `classifier_dev/RETIRED_RULES.md`, with one entry per removed rule: its purpose, what it was tested on and why it was left off, the last commit that has the code (so it can be brought back with `git show`), and the README section with the results. Candidates: `crypto_split_method` 'gmm' branch, `crypto_red_valley`, `crypto_sat_follow`, `crypto_spec_mix`, `euksyn_max_syn_PE_prc`, the `syn_PE_noise_*` block, `peeuk_spill_method` 'mad'.
- **SYBR runs (decided 28 Nov):** Euk in hbac runs should include PE euks, so it is comparable with phyto runs (Euk + crypto + Euk with Syn). Done in step 1 or 3 for `assign_class_hbac`: PE-bearing Euks between the SYBR spectrum and the Syn colour, now left unassigned, get a class (and the Pro rule gets a no-PE test).
- **SYBR PE euks (decided 29 Nov, replaces the above):** left unassigned. In the 176 held-out SYBR runs the unassigned band between the SYBR spectrum and the Syn colour (chl excess, not Syn, larger than Pro) holds 562,835 events, nearly all hand none; it is one continuous streak of unstained particles along the SYBR spillover line in GL2 vs BL3, with no separate PE-euk group (AT46 C01N13: 29,391 of 29,905 hand none; plots `output/discrete/examples/sybr_band_*.png`). Those with PE excess and chl:size above 0.6: 190,046, 92% hand none, 2,746 hand Euk. Crypto PE:chl (~ -0.5) sits only ~0.3 above the stained bacteria's (~ -0.8), inside the particle streak. Syn-coloured events too large for Syn: 2,611, none hand Euk (Syn clumps or Syn on particles). SYBR Euk counts therefore leave out PE euks and are not directly comparable with phyto Euk (Euk + crypto + Euk with Syn). A BL2:GL3 split of crypto PE from the streak was not tried.
- **Detritus cut in Pro runs (decided 29 Nov):** Pro have their own chl:size cut (`detritus_max_chlSSC_pro`, 0.04) in every file; every other class keeps 0.6, Pro runs included (before step 3 the wrapper lowered the cut to 0.04 for every class in Pro runs). Against step 2, in the preserved Pro runs: Syn → 0 2,123 (702 hand Syn, 611 none), Euk → 0 2,124 (531 hand Euk, 896 none), Pro → 0 6,639 (4,628 none, 325 hand Pro); net 6,165 events toward the hand gates. Dim preserved Syn below 0.6 (chl:size down to ~0.26) are lost in Pro runs as in CHL runs.

## Step 1 results (29 Nov 2026)

`class_rules.m` holds each class's conditions; `apply_class_rules.m` applies them to every event after the last v2 step and again after the preserved wrapper (`info.rule_ref` carries v2's references to the wrapper). The catch-all only proposes a class: the event keeps it if it meets that class's rules and the catch-all's own conditions (no Pro; Euk chl floor; class 6 only inside the file's class-6 cluster; Syn no larger than the Syn-on-particle size cut). `classifier_baseline_labels.m` tabulates the changed events by reference label (hand gates for preserved runs, old classes for live runs).

Fixes made while checking against the caf0118 baseline:
- **Syn window.** The Syn check's window is centred on the Syn components; the catch-all used to test against the checked Syn (`syn_size`, `syn_PEchl`, re-centred after the check). With the check's window alone, 20,333 live Syn went to 0 (AR92 15Aug2025(19) Euk(13): 3,628 small Syn, Syn peak −1.01 before the check, −1.35 after). The rule window is now the union of the two.
- **Faint PE-trigger group (`pe_syn_trim`).** The trim finds its valley in the BL3 density of the Syn. With the catch-all Syn now passing the detritus test, the density changed and the trim flipped in two runs (EN720 C16N19 PE: 9,541 Syn removed; EN617 C12N16: 1,185 extra Syn). The trim now measures the catch-all Syn proposals that pass every Syn rule but the detritus test, as before; the two runs are back within a few dozen events.
- **Catch-all Syn size cap.** The old catch-all capped Syn at the Syn-on-particle size cut; the Syn rule rejects larger events only below the Syn chl trend. Without the cap, 6,335 preserved and 1,372 live events became Syn, ~0.5 log larger than Syn (hand none: EN655 C07N13 289 of 343, EN706 C20N22 223 of 223). The cap is a catch-all condition again.

Class changes against caf0118 (step1d baseline; references: hand gates for preserved, old classes for live):

| change | live | preserved | reference |
|---|---|---|---|
| Syn → 0 | 3,542 | 10,428 | live 2,526 old Syn; preserved 5,272 hand Syn, 1,399 none. Catch-all Syn failing the GL2:GL3 window or detritus test: step 3 |
| bright crypto → 0 | 1,120 | 629 | live 659 old crypto; preserved 278 hand Euk, 96 none. Spectrum route's `spec_ok`: step 3 |
| Euk → 0 | 208 | 2,366 | preserved 1,150 hand none, 153 Euk: Euks from routes that skipped the Euk chl:scatter cut |
| Syn clump → 0 | 295 | 1,321 | preserved 711 hand none: catch-all clumps at the detritus edge |
| Pro → 0 | – | 699 | 284 hand none, 18 Pro; 231 in EN706 C20N16 (no hand Pro; large-Pro fit, step 3) |
| 0 → Syn | 178 | 710 | live 100 old Syn; preserved 325 hand none, 92 Syn |
| bright → dim crypto | – | 343 | 192 hand Euk, 21 PE euk |
| dim crypto → 0 | 67 | 271 | preserved 86 hand none, 43 PE euk, 40 Euk |
| Euk with Syn → 0 | 44 | 40 | |

Catch-all cryptos left unassigned (decided 29 Nov): the hand gates agree; none are Syn clumps (crypto-type spectrum).

## Step 2 results (29 Nov 2026)

`class_labels.m` sets the Syn type and the flags of unassigned events (and the split-Syn counts, `dropout_frac_syn`) from the final classes. v2 keeps the per-event masks it needs in `info.label_ref` and calls it at its end; the preserved wrapper calls it again after its class changes (its Euk chl:size cut adds to the flag-5 mask). Flag 1 is read from `info.trace.euksyn_lowchl`, which both rule checks add to. §2 fixes: split-Syn parts are set to 0 before typing; flag 5 before flag 4; the Pro-in-Euk-run pile (flag 3) no longer overwrites flags 1, 2 and 5; Syn clumps (11) get a Syn type (`syn_mix.soft` has a row per class 2/5/8/11). Pro in Euk runs without the Pro GL2 ceiling (§2, last item) changes classes, not labels: step 3.

Against step 1 (step1d), no class changed (live 360 runs, preserved 521). Labels:

| change | live | preserved |
|---|---|---|
| flag 4 → 5 (small no-PE Euks cut for low chl) | 1,770 | – |
| flag 3 → 2 (Pro-in-Euk-run pile had overwritten flag 2) | 504 | – |
| flag 2 → none (events the wrapper later assigned) | – | 24,008 |
| none → flag 5 (wrapper's Euk chl:size cut) | – | 7,817 |
| unassigned events with a Syn type | 0 → 0 | 24,672 → 0 |
| Syn type given to Syn clumps and wrapper-made Syn-bearing events | 2,091 | 905 |
| Syn type changed among Syn (mixture refitted on the final Syn) | – | 10,575 |

## Step 3 results (30 Nov 2026)

Main-path fixes (v2):
- `has_pe` is false for split-Syn parts and merged events (`noblue`, `nogreen`, `mergedg`), so they no longer enter PE rules; the PE-euk step needs chl, no pile event and no Pro.
- Files with no Syn get defaults for `syn_BL3` (`syn_BL3_default`, 0.23) and `syn_GL2GL3` (`syn_GL2GL3_default`, 0.35), so the dim/bright crypto split works there.
- The low-chl Euk-with-Syn check and the class-6 cluster test moved out of `if any(pe3)`.
- `euk_back` pile gate: already covered by step 1 (the Euk rule has `~pile_ev`).
- Pro detritus test uses Pro's own cut (`detritus_max_chlSSC_pro`) in v2, in `class_rules` and in the Pro candidates of `name_components`. A component below the 0.6 cut kept only as a Pro candidate goes to 0, not Euk, when the Pro tests reject it (EN727 C06N01 CHL: 525 Euk where the hand gates have 11; without this, step3b lost 1,300 events net in CHL runs).
- Syn GL2:GL3 window: `syn_GL2GL3_tol` 0.15 → 0.25. Events failing only the window were mostly within 0.10 of it and mostly reference Syn (live 2,465 of 2,933 old Syn; preserved CHL 1,540 of 2,180, PE 2,615 of 3,338, Pro 509 of 709 hand Syn). The detritus test stays: events failing only it are mostly hand none (PE runs 70,518 none, 4,246 Syn).
- Bright cryptos (`spec_ok`): the spectrum route also accepts events with PE more than `crypto_min_PE_above_syn` (~10 Syn) above the file's Syn, since a Syn on a particle carries ~1 Syn of PE (live: 761 such events, 659 old crypto, 18 old Syn).

Wrapper and SYBR fixes:
- Pro runs no longer lower the detritus cut for every class (see Decisions, 29 Nov).
- `cryptokeep` changes only events now 0 or Euk, and splits dim/bright by PE as v2 does.
- Large-Pro pool: unassigned events rejoin it only without PE (`PEchl < pe_min_PEchl`).
- SYBR Pro: PE:chl must be at least `cfg.hbac.pro_below_sybr` (0.3) below the stained bacteria's; others are bacteria if stained, else 0. Hand Pro sit 0.41–0.85 below.

Baselines (references: hand gates for preserved, old classes for live):

| baseline | against | change |
|---|---|---|
| step3c (main path, detritus cut in Pro runs) | step2 | live 1 event; CHL 5 runs, 61 events, net +5; Pro runs 13,174 events, net +6,165 toward the hand gates |
| step3d (GL2:GL3 window, `spec_ok`) | step3c | live 0 → Syn 2,856 (2,115 old Syn, 175 crypto, 42 none), 0 → bright crypto 938 (640 old crypto, 74 none); preserved 0 → Syn 6,067 (3,780 hand Syn, 171 none); net +506 in Pro runs, +1,574 in CHL runs |
| step3e (large-Pro pool, SYBR Pro) | step3d | live unchanged; SYBR Pro → bacteria 9,414 and → 0 4,312 (10,548 hand none, 3,151 hand bacteria, 2 hand Pro, 25 Syn or Euk); Pro runs net +112, CHL runs net −14 (EN720 C07N06 loses 90 hand Pro; EN649 C06N06 gains 49 Pro, hand none) |

EN706 C20N16 CHL pro after step3d: its 378 Pro (all hand none, a trigger-edge streak; the hand gates have no Pro) go to 0. Of its 89 Syn lost, 51 are hand Syn, 48 of them failing the detritus test at chl:size 0.21–0.75 (0.07% of the run's hand Syn).

Left for step 4 (reference fragility; decided 30 Nov):
- **EN661 06Feb2021(5) Sample(5)** (live): few Syn (16 at the old window). The wider window adds 59, 44 of them old-class none and up to size +0.6, so `syn_size` moves −1.09 → −0.11; the Euk minimum size moves with it (321 Euk → 0, 306 old Euk) and Pro in the Euk run takes 292 events (242 new, old-class none).
- **HRS2303 2May2023(2) Sample(13)** (live): 6 more Syn shift the low-chl events enough that the Euk chl:size pile gate finds its peak at 0.19 instead of 0.62 above the chl edge and cuts the small-Euk group (144 Euk → 0, 131 old Euk). The pile-gate comment names this file as its tuning case.

## Step 4 results (30 Nov 2026)

References after moves (v2; §3):
- **Syn reference:** taken once after the Syn check from Syn no larger than `syn_ref_max_size` (−0.5), when there are at least `syn_ref_min_n` (20) of them (`syn_ref_stable`), and again before the class rules. It no longer moves with a few large events named Syn: EN661 06Feb2021(5) Sample(5) keeps `syn_size` −0.93 at window 0.15 and 0.25 (was −1.09 and −0.11).
- **Euk references:** the Euk chl:size cut, the Syn-reject test's Euk line, the PE:chl median of the PE Syn check and the Pro GL2 ceiling use Euks without PE (`euk_ref_set`; all Euks when fewer than 20). One Euk line serves the Syn-reject test and `R.euk_line`.
- **Euk-with-Syn low-chl test:** keeps its line fitted to all Euks (and `G.euk_line` for `class_rules` with it). Fitted to Euks without PE, the line rose in AR39B and 953 live events went from Euk with Syn to 0 (898 old-class crypto).
- **Crypto spectrum:** the crypto split, the catch-all crypto split and `G.dBc` use the same Syn as `dB_cut` (`syB`); the second Syn set (`syC`) is gone.
- **Euk chl:size cut** is not recomputed from the Euks that survive it: it would ratchet upward.
- **Pile gate:** a test that the pile peak stand 1.2× above any peak further up was tried and dropped. It turned off the cut in files with a real trigger pile, whose peaks stand only 1.0–1.15× above the next (EN661 04Feb2021(1) Sample(1): +277 Euk, 267 old-class none). The ratio stays in `info.euk_chl_pile_ratio` as a diagnostic.
- `info.dim_euk` records the class-10 candidate count and the Syn size it used.
- Left for later: the wrapper (`assign_class_discrete`) still takes its own `syn_size` as the median of class 2 at several points (step 6).

Baseline step4b against step3e (references: hand gates for preserved, old classes for live):
- **Live:** 202 runs changed, 2,846 events, net +350 toward the old classes.
  - EN661 06Feb2021(5) Sample(5): +348 (the Syn reference).
  - HRS2601 22Apr2026(5) Sample(19): +163 (428 Euk → 0 or Pro, 342 old-class none).
- **Preserved:** CHL runs net +398 toward the hand gates (Pro → 0 554 and → Euk 408; 754 hand Euk). Pro runs net +2.

Still fragile (left open):
- **HRS2303 2May2023(2) Sample(13):** unchanged from step3e (594 Euk, old classes 793). The pile peaks at 0.19 and 0.62 above the chl edge are within 3% in height, and the gate takes the higher one as the pile.
- **AR78 30Oct2023(2) Sample(9):** −98. The pile peak moves 0.28 → 0.71 above the edge (two near-equal peaks), so no cut: +210 Euk, 154 old-class none.
- **EN661 03Feb2021(6) Sample(39):** −130. Class-10 candidates fall from 204 to 190, below `dim_euk_min_n` (200). They stay Euk, join the pile test and move its peak 0.11 → 0.55, so no cut: +341 Euk, mostly old-class none.

The pile gate's choice between near-equal density peaks, and count thresholds such as `dim_euk_min_n`, need a less brittle test.

## Step 5 results (30 Nov 2026)

`class_scheme.m` (Attune root) holds the class, Syn-type, bacteria-type and flag codes with their names, colours, table column stems, class_log names, review-page drawing (density or points), the Syn-bearing classes and the score groups, plus the notes written into class files.
- **Readers:**
  - `process_cruise` (class-file notes, class_log count columns)
  - `generate_attune_table`, `preserved_table`, `merge_discrete_tables`
  - `class_labels` (Syn-bearing classes)
  - `review_config`, `review_qc`, `review_frame`
  - the scoring maps in `score_discrete`, `holdout_score`, `holdout_review`, `plot_discrete_file`, `live_holdout_review`, `classifier_baseline_labels`
  - `plot_class_cytograms`
- **Test:** `test_class_scheme` checks that every class, Syn-type, bacteria-type and flag code in the newest baselines is in the scheme, and that Syn types sit only on Syn-bearing classes.

Decisions (30 Nov):
- **Syn types:** counted for every Syn-bearing class (2, 5, 8, 11) in both tables.
  - Live AttuneTable gains `Syn_clump_type*_count`.
  - DiscreteTable gains `euk_with_syn_type*`, `syn_on_particle_type*` and `syn_clump_type*` (cells per ml), each set within its class's own count (Euk with Syn up to 20 µm); `merge_discrete_tables` carries them with `syn_types`.
- **Flag 7** (unpaired green part of a split Syn): its own column in the live AttuneTable only; the preserved, EDI and volume-distribution outputs stay as they are.
- **Movie frames** (`make_movieframe_*`, in the separate peacock repo, old class scheme): left out; the movie step was removed (28 Nov).
- **Class 10** has no DiscreteTable column: preserved runs do not assign it (`discrete_config` `dim_euk_class = false`).

Other fixes:
- The class-file notes now list class 9, say class 6 has its own table columns (not "counted as Euk"), give the Syn-bearing classes as 2, 5, 8, 11, and describe flags 5-9.
- The `assign_class_v2` header lists every code.
- The review pages take class 11 into the Syn type views and QC Syn-type counts.

Checks:
- **EN727 tables:** built from copies of its class files with the step 4 and step 5 builders. Every shared column is identical; the new columns are the Syn-type columns above.
  - The DiscreteTable's Syn-on-particle and Euk-with-Syn types sum exactly to their class.
  - Its Syn clumps are all `syn_type` 0: those class files predate step 2, when the typer first saw the final class 11. They type once the cruise is reclassified.
- **Classifier baseline:** step5 against step4b: 360 live and 521 preserved runs, 0 class, flag or Syn/bacteria-type changes (step 5 changes no classifier logic).

Left:
- `review_viewer_template.html` still writes its metric labels by hand.
- `live_holdout_score` and `score_agreement` still pool PE euks as 3 rather than through the score maps.
- `plot_v2_rules` has its own older colours.
- The preserved table's size caps (crypto and Euk with Syn up to 20 µm, class 6 all sizes) are unchanged.

## Step 6 results (30 Nov 2026)

Settings cleanup (§5). No class should change; the baseline checks that.

Removed (switches that were off, with their code and settings), each listed in `RETIRED_RULES.md` with its purpose, tests, README section and the last commit with the code (`9ceac0e`):
- the crypto two-group fit (`crypto_split_method` 'gmm', with the single-group and outlier rules), and the setting itself: 'gmm2d' is now the only crypto split, live and preserved
- `crypto_red_valley` (`red_valley`), `crypto_sat_follow`, `crypto_spec_mix` (`crypto_mix.*`, `crypto_mix_fit`, `crypto_mix_red`, `band_sd_of`)
- `euksyn_max_syn_PE_prc` (class-5 PE ceiling) and the wrapper's `cryptokeep` exclusion of the events it moved
- `peeuk_spill_method` 'mad': the spill floor is always capped at the residual valley
- the `syn_PE_noise_*` block (settings never defined)
- `catchall_peeuk_det` and `cfg.preserved` (never read)

Every setting the classifiers read is now defined, and every defined setting is read:
- new: `cfg.seed = 1`; `lp_comp_take_prolike`, `lp_sib_after_large`, `lp_fit_above_floor` (all true, as their fallbacks)
- `isfield` fallbacks on defined settings removed (v2, wrapper, `class_labels`, `class_rules`)
- `review_qc` no longer reads `syn_PE_noise`

One Euk chl:size cut: `euk_chl_cut.m`, called by `assign_class_v2` (live, `euk_chl_in_v2`) and `assign_class_discrete` (preserved). Its settings are defined once in `classifier_config`; `discrete_config` changes only `euk_chl.pile_gate` (false: the trigger-pile gate stays live-only, as before). In the wrapper `info.n_euk_lowchl` now counts the chl:size test only, as in v2 (it was the total).

Hard-coded counts named: `sig.min_ref_n = 50` (v2's reference sets: Syn spectrum and size, Euk chl-size line, pulse width, GMM fit, class-5 PE floor) and `discrete_config` `wrapper_min_syn_n = 20` (the wrapper's Syn size). Values unchanged.

Checks:
- **Classifier baseline:** step6 against step5, 360 live and 521 preserved runs, 0 errors: 0 class, flag or Syn/bact type changes (behaviour-neutral, as intended).

Left:
- The other duplicates in §5 (Syn tolerance window ×3, crypto spectral cut ×3, `syn_PEchl_tol`'s six roles, `crypto_min_PE_above_syn` two, the +0.06 preservation shift set twice) and the remaining hard-coded offsets (`floor.SSC + 0.1`, `edge.BL3 - 0.05`, KDE bandwidths): naming them changes no class but touches many rules; left for when those rules are next changed.
- README sections still describe the removed switches as code kept off (step 7).

## Step 7 results (30 Nov 2026)

Docs only; no code changes apart from comments, so no classifier baseline.

- **`CLASSIFIER_RULES.md` (new):** each class as the code assigns it now, with its routes and rules (from `class_rules` and the main rules), the order of steps in `assign_class_v2`, Syn types, flags, SYBR runs and the preserved settings that differ from live. Linked from the v2 header and `DOCS.md`.
- **README:** a note at the top that it is the development log, pointing to `CLASSIFIER_RULES.md`, `RETIRED_RULES.md` and this review. Sections on removed switches (`'gmm'` split, single crypto group, `crypto_outlier_sd`, `crypto_robust_compact`, `crypto_red_valley`, `crypto_sat_follow`, `crypto_spec_mix`, `euksyn_max_syn_PE_prc`, `peeuk_spill_method`, the Euk no-PE noise floor) now say the code was removed. The low-chl Euk-with-Syn line no longer says they go to 8. PE gap scores: both the README range and the config comment's are given. The `pro_pick` note is brought up to date.
- **§6 comment items:**
  - already fixed in steps 1–6: the `'gmm'` preserved-split comments (code removed), `classifier_config` low-chl Euk-with-Syn comment, the v2 and `process_cruise` class and flag lists, `generate_attune_table` class 6, `crypto_mix` comments (removed);
  - fixed now: v2's class-6 comment (class 6 has its own table column, not Euk), the wrapper header's class list (6 and 11 added; no 10 in preserved runs), a stray comment in `discrete_config` after `pro_lb_max_frac_near_edge`.
- **`DOCS.md`:** lines for `CLASSIFIER_RULES.md`, `RETIRED_RULES.md` and this review.

## Step 8 results (30 Nov 2026)

Fixes from examples found in the hold-out views (not in the review list above).

- **Syn on particle (8) needs a chl trigger edge.** In preserved PE runs (no chl trigger) the class was the particle cloud: TN368 15N24(1) PE, 160 events, all hand none. None are assigned there now.
- **Euk with Syn (5), preserved runs, needs detected PE** (`discrete_config` `euksyn_need_pe = true`): bright Euks whose chl spillover just cleared the PE-euk spill floor entered class 5 without PE (TN368: 20, all hand none; MV418N01 CHL: 64, 49 hand Euk) → Euk. Live runs skip it: there `has_pe` is a fixed PE:chl cut that bright Euks carrying one Syn's PE fail (a first version applied it live too: live net −1,332).
- **Syn clumps in Euk with Syn:** class-5 events with PE more than `euksyn_max_PE_above_syn` (0.6, about 4 Syn) above the Syn GL2 mode (per-event PE estimate `rule_ref.pe_est`, from BL2 where GL2 saturates), on the Syn PE:chl line (`euksyn_clump_PEchl_tol` 0.3) and meeting the class-11 rules → Syn clump (11). MV418N01 CHL: 198 GL2-saturated events with about 12 Syns' PE. A first version unassigned every class 5 above the ceiling, losing real Euk with Syn in live EN668/EN706/EN644 runs; only Syn-line events move now.
- **Wrapper Syn size** is v2's Syn reference (`info.rule_ref.syn_size`, local `wrapper_syn_size`) in all six places it used the median size of class 2; `wrapper_min_syn_n` still gates the steps that need the run's Syn.
- **Pro pile test:** a population is the trigger-noise pile if its pulses are short (as before) or its chl is collapsed on the edge (chl SD below `pile_max_sd_chl`, more than `pile_min_frac_edge` within 0.1 of it, no size–chl relation). AR70B 17Nov2022(53) Sample(50): 614 "Pro" → 0.
- **Rest of the Pro cluster** (files run without Pro settings): where a mixture component's events are mostly Pro, its Euks within the Pro step's limits become Pro. AR39B 08Oct2019c Sample(63): 4,481 Euks of the Pro cluster → Pro. It runs after the Euk chl:size cut; a first version ran before it and turned the cut's low-chl events into Pro (AR79 08Nov2023(9) Sample(35): −1,538 against old classes; EN644 22Aug2019a Sample(53) the same on a smaller scale), both now unchanged.
- **AR39B 08Oct2019a Sample(23) Pro left as they are:** compared with preserved cast 12 (L9, 25 min earlier), hand Pro relative to Syn are size −0.35 and chl:size −0.79; the fraction above the underway edge gives 1.07–1.20× Syn against 1.08 underway, so the low-trigger Pro are real.

Checks (`classifier_baseline('step9','both')` against step6, 360 live and 521 preserved runs, 0 errors; `refscore` net events toward the reference):

| | changed | net | main transitions |
|---|---|---|---|
| live (old classes) | 8,221 | +2,718 | 8→0 2,393 (+2,120); 7→0 878 (+829); 1→7 4,722 (−70: old classes have no Pro in these runs; 4,481 are AR39B Sample(63)); 5→11 199 (−160: old PE euk) |
| preserved (hand gates) | 43,034 | +38,573 | 8→0 38,450 (+37,148); 5→1 2,486 (+1,459); 5→11 1,111 (−13: hand none) |

Preserved by run type: PE +37,802, CHL +612, pro +159. Worst runs: live −12 (HRS2303 04May2023(7) Sample(38)), preserved −81 (EN649 Feb2020 C02N03 CHL).

## Step 9 results (1 Dec 2026)

Fixes from examples found in the hold-out views.

- **Preserved crypto keep, dim or bright by the PE estimate.** The wrapper's kept cryptos took dim or bright from GL2, which saturates in bright cryptos; they now use v2's per-event PE (`rule_ref.pe_est`, from BL2 where GL2 saturates) and GL2-saturated events (`rule_ref.satG2`) are bright. AR99 C03N01: 95 HighP_Euk events were dim.
- **Dim/bright PE split counts every event in the fit.** The minimum count (`crypto_split_min_n`) counted only unsaturated main-spectrum events, so a run whose bright cryptos mostly saturate GL2 skipped the split. AR99 C03N01: 35 such events, no split, 26 hand LowP went bright. Now the split is at −0.11 / 0.72 (gap ratio 0.08) and all 121 HighP-gate events are bright, all 176 LowP-gate events dim.
- **Crypto on both spectra** (`crypto_both_spectra`, live and preserved): BL2:GL3 below the median-relative cut and GL2:GL3 below every Syn type. Where the Syn spectrum has a long low tail the BL2:GL3 low end (dB_low) falls below the file's own cryptos. AR92 C25N02: 62 hand PE euks at BL2:GL3 −0.41, GL2:GL3 −0.51 went to Euk with Syn; LowP-gate events in class 5 77 → 25.
- **Large Pro in SYBR runs counts stained candidates for the ratio** (`hbac.lp.min_stain` −0.5, `min_ratio` 1.5 (was 2), `min_frac_stained` 0.5; `min_n` 200 still counts all candidates). EN720 C08N09: two streaks above the bacteria in BL3 vs BL1, 2,444 events, 52,000 per mL against 46,000–47,500 hand Pro in its CHL and Pro runs, were Euk (ratio 1.96). Candidates' median stain (BL1 − SSC) is −0.11 to +0.25 in hand-Pro runs and −0.60 to −0.84 in the unstained particle runs (EN644 C22N14, EN661 C13N06, AT46 C01N13), which stay off. A first version also applied `min_n` to the stained count and turned EN687 C16N02 off (194 of 235 stained; 184 hand Pro → Euk).

Crypto checks by hand gate membership (HighP_Euk; LowP_Euk or LowP_Euk_plus and not HighP), 34 changed preserved CHL/PE runs with gate assignments — the hand-class scoring counts events in both the Euk and a PE-euk gate as Euk, so it undercounts these fixes:

| | step 8 | step 9 |
|---|---|---|
| HighP-gate events dim (3) | 300 | 51 |
| LowP-gate events bright (4) | 151 | 51 |
| HighP-gate events in Euk with Syn (5) | 128 | 107 |
| LowP-gate events in Euk with Syn (5) | 203 | 146 |

17 runs better, 16 the same, 1 worse by one event (AT46 C17N02). Largest: AR99 C03N01 +250, C03N04 +116, AR92 C25N02 +102, EN727 C20N02 +54, MV453N02 +52, AR99 C02N16 +48.

SYBR runs (176 held out) against the hand gates: 4 changed, net +955 events: TN368 C10N14 +419 (Pro 98 → 568, hand 635), EN720 C16N03 +357 (65 → 502, hand 430), TN368 C116N12 +179 (47 → 268, hand 275), EN720 C08N09 0 (490 → 2,934; its SYBR run has no hand Pro gate).

Live runs (`refscore` against old classes): 115 changed, 434 events, net −114; 432 of them from `crypto_both_spectra`. 5→4 125 (old PE euk 78, none 40): Euk with Syn at about 8–10 Syn of PE on the bright crypto spectrum, at the edge of the crypto pile (AE2426 10Nov2024(11) Sample(50) 45, HRS2609 Pro(10) 24); kept, the old classes call them none or Syn. 0→4 126 (old none 96): mostly a few events per run at about a quarter Syn of PE on the crypto spectrum next to the Euks (AR79 12Nov2023(3) Sample(7) 7), uncertain. 1→0 38 (old Euk 31): knock-on through the catch-all. AR78 02Nov2023(4) Sample(36) dim cryptos checked in BL2 vs GL3: two groups below the Syn line (32 on the bright crypto band at low intensity, 14 red-shifted), none in the Euk cloud.

Baselines (`classifier_baseline('step10','both')` against step9, 360 live and 521 preserved runs, 0 errors): live 115 runs changed (434 events); preserved 65 runs changed (4,404 events: 1→7 3,572 in the SYBR runs; 3→4 328, 4→3 145, 5→3 93, 0→4 82, 5→4 60). `refscore` against the hand classes, CHL/PE/Pro runs: 832 events, net −74 (CHL −76, PE +5, pro −3), mostly 0→4 events outside the hand PE-euk gates and the dim/bright moves the hand classes cannot score; the gate-membership counts above are the check for those.

## Preserved hold-out review after step 9 (1 Dec 2026)

Tried and reverted (no code change):

- **Euk rescue in detritus-named and Syn-check-rejected components** (TN368 C16N14, small Euks): recovered 169 of 827 hand Euk; the chl gap and the per-file Euk chl:size cut still remove the cluster. Left as a known limit.
- **One spectral group for crypto** (SG2105 C13N24 crypto split): SG2105 has a dip (gap ratio 0.46), so it was unchanged, while the rule merged real splits (TN368(1) C02N12 dim 102 → 0, EN706(2) C20N16 dim 164 → 0, MV361N03 dim 163 → 10). Left as a known limit; its split comes from the red-spectrum cut against an all-type-C Syn reference.
- **Edge-cut Pro in Pro-setting files with no Pro** (TN368 preserved(7) C114N18: 376 hand Pro just above the chl edge, in a component named none). On that file 305 Pro, 167 hand Pro, 138 hand none. Baseline (step 11 against step 10): live 17 runs, net −12,131 (0→7 18,392, of them hand none 15,211; AE2426 proV400_bl3 runs about −2,400 to −3,600 each); preserved 125 runs, net −17,700 (0→7 19,873, hand none 17,115; 1→7 1,746, hand Euk 1,234). In most Pro-setting runs without Pro the edge events are noise and particles. Left as a known limit.

Left as they are:

- **AR39B C12N08_lower_thresh**: 574 hand Syn in a compact cluster on the chl trigger edge (chl −1.24, edge −1.37) with PE about 20 times below the main Syn, on the Syn spectrum. PE:chl 0.87 (Syn window high 0.60) and PE below the Syn PE floor; mixture component named none. Lowered-trigger run; loosening the Syn check would let the PE-trigger pile and Syn-pigment particles in elsewhere.
- **AT46 C17N02** (class 6 accepted): class 6 (266) covers one band at PE:chl about −0.9 that the hand gates split into HighP_Euk (122 in class 6) and LowP_Euk (44), leaving the dim end (99) none. Hand HighP elsewhere: none 77, bright crypto 52 (GL2 saturated, PE from BL2), Euk with Syn 13.

## Step 12 results (1 Dec 2026)

**Syn clump PE cap** (`syn_clump_max_PE_above_syn` 1.5, class_rules): class 11 PE (`pe_est`) at most 1.5 log10 (about 30 Syns) above the file's Syn median GL2 (`rule_ref.syn_GL2`). Live EN644 23Aug2019f Sample(22): 16 catch-all events with crypto neighbours, 1.78 above the Syn median in PE (about 60 Syns) and about 100 Syns in chl, BL2:GL3 −0.23 just above the crypto cut (−0.31), were class 11; now unassigned. MV418N01, where class 11 was written: 205 clumps, at most 1.29 above the Syn median, unchanged (a 1.3 cap left a margin of 0.01).

Baselines against the code before the cap (`gl3`, HEAD 8337445 after the GL3 bead change; `step12` with the cap; 360 live and 521 preserved runs, 0 errors): only class 11 changes. Live 111 runs, 374 events, net +173 against the old classes: 11→0 249 (old PE euk 183, none 66), 11→5 125 (old PE euk 107, none 18). Preserved 55 runs, 230 events, net +76 against the hand classes: 11→0 77 (hand none 75), 11→5 153 (hand none 147). No run worse; at most 7 to 19 events per run.

## Step 13 results (2 Dec 2026)

**Catch-all crypto margin** (`catchall_crypto_margin` 0.1, assign_class_v2 catch-all): catch-all events with crypto neighbours less than 0.1 log10 above the crypto cut in BL2:GL3 take the crypto spectrum and PE-euk test (with PE above the large-Euk spillover trend, pigment, size above Syn, chl:size above the detritus cut, not pile) and become 3 or 4 when they meet the crypto rules, instead of Syn clumps. Live AR70B 17Nov2022(40) Sample(37): bright crypto cloud straddling the cut (90th percentile 0.03 below it); 15 of 21 class 11 → 4, the other 6 further right stay clumps. EN644 23Aug2019f Sample(22): the 14 events the step 12 cap had left unassigned → 4. AR77 11Oct2023(12) Sample(43) (clumps about 0.33 above the cut, 159) and MV418N01 (205 clumps) unchanged.

Baselines against HEAD 91f668a (`s12`, from a worktree; `step13` with the margin; 360 live and 521 preserved runs, 0 errors): only moves into crypto. Live 81 runs, 283 events, net +134 against the old classes: 11→4 224 (old PE euk 89, none 127, Syn 8), 0→4 59 (old PE euk 52, none 7); worst runs −1 (five). Preserved 33 runs, 92 events, net −4 against the hand classes: 11→4 81 (hand none 79), 11→3 3 (none), 0→4 8 (none 5, Euk 3); worst runs −1 (EN617 pro runs).

## Step 14 results (2 Dec 2026)

SYBR runs (`assign_class_hbac`), tested on the 176 held-out SYBR runs against the code before the step (scratch tests, not the full baseline). The usual held-out score pools Pro with bacteria in SYBR runs, so Pro was counted against the hand Pro gates (24 runs, 16,941 hand Pro).

**Pro below the chl-excess cut** (`pro_ext`): EN720 C08N09, cut 0.57 above the bacteria core (4 robust SDs), crossed both Pro streaks; Pro-coloured events between 0.25 above the core and the cut become Pro when most of their nearest Pro/bacteria neighbours are Pro, downward only (BL3 below the run's Pro median) and with Pro-like chl:size (below 1.5). Without the last two, EN655 C07N13 (no Pro in its CHL/PE runs; 114,000 Euk per mL) grew 83 wrong Pro on a stained picoeuk cluster into 546 hand Euks.

**Pro off the BL1 trigger floor** (`pro_min_above_bl1_edge` 0.3): EN727 C11N14 had 102 "Pro" 0.01-0.22 above the BL1 edge, none in a hand gate. In runs without hand Pro, auto Pro 19,291 -> 4,963 (MVCO MV425N04 769 -> 39, EN644 C23N13 627 -> 20, EN715 C02N04 525 -> 29).

Pro, both changes: runs with hand Pro, hand Pro caught 10,886 -> 12,300 (64% -> 73%), auto Pro 12,947 -> 12,976 (AR38 C12N15 3,088 -> 3,569, EN706 C13N12 96 -> 292, EN644 C12N07 1,912 -> 2,176, AR39B C10N07 1,252 -> 1,482); hand Euk or Syn made Pro 8. Costs: 193 hand Pro lie within 0.3 of the BL1 edge (EN687 C26N03 hand 22, caught 2 -> 0); the chl:size limit gave up about 400 hand Pro caught (AR38 C12N15, EN706 C13N12). EN720 C08N09 2,557 -> 3,029 Pro.

**Syn groups with too little chl** (`syn_gmm.max_chl_below` 0.7): EN688 C08N23 had 1,961 Syn against 601 hand (3.7x; CHL run 9,438 auto vs 7,622 hand per mL): two fitted groups with Syn-like PE (-0.95, -0.80) but chl 0.79 and 0.93 below the Syn group were Syn. They and the rule Syn inside them are dropped: 1,961 -> 1,054 (hand Syn caught 550 -> 475; part of the hand Syn gate reaches into the band). At 0.5, dim real Syn groups (0.54-0.59 below: EN720 C16N06, AR39B C10N07, TN368 C49N12) lost 123 hand Syn, so 0.7: only EN688 C08N23 and EN627 C24N06 change (920 Syn removed, 77 hand Syn), hand Syn caught 315,739 -> 315,662 of 331,739. Not fixed: AR39B C13N02 (110 extra Syn in a group 0.51 below) and EN617 C21N05 (a mixed group 0.54 below).

Open: AR39B C06N20 has 67,000 Pro per mL in its Pro run and 8 in the SYBR run (the whole streak lies under its cut 0.70 above the core, so the extension has no Pro to grow from); stained picoeuks smaller than SSC -1.2 stay bacteria (EN655 C07N13).

## Step 15 results (2 Dec 2026)

**Pro streaks under the SYBR chl-excess cut** (`hbac.pro_streak`, assign_class_hbac). The bacteria's BL3 − BL1 spread grows toward the BL1 floor (AR39B C06N20 robust SD 0.18 at BL1 −1.7, 0.07 at −0.5; EN720 C08N09 alike), so the single core cut (median + 4 SD, 0.70 in AR39B C06N20) is set by dim bacteria and can sit above a whole Pro streak. The search fits the core's median and SD against BL1 and takes Pro-coloured, stained, Pro-sized events off the BL1 floor more than 2.5 SDs above that line where they bunch in BL1 (0.05 bins: 0.03–0.08 of the core in the Pro bins, ~0.0005 elsewhere); the step 14 extension then grows them down.

Held-out SYBR runs against step 14 (scratch test, 176 runs, not the full baseline): 7 runs change; no hand Euk or Syn made Pro. Runs with hand Pro: hand Pro caught 12,300 -> 12,645, auto Pro 12,976 -> 13,568; added 748 (hand Pro 501, hand bacteria 247; EN706 C13N12 292 -> 477 of 2,698, AR38 C12N15 3,569 -> 3,729). Runs without a hand Pro gate (their Pro sit in the hand bacteria): AR39B C06N20 0 -> 816 (10,200 per mL; Pro run 66,800 auto), AR39B C11N16 1 -> 631 (7,900; Pro run 97,500 auto, 79,700 hand), AR38 C08N16 9 -> 228 (2,850; Pro run 26,900 auto, 21,800 hand), EN644 C13N13 4 -> 199 (2,500; Pro run 225,700 auto, lower bound), EN720 C08N09 3,029 -> 3,251. These are real Pro but 3-15% of the Pro-run counts: most Pro in those SYBR runs sit inside the bacteria cloud, so SYBR Pro there are lower bounds.

## Step 16 results (2 Dec 2026)

**Large SYBR Pro only where stained** (`hbac.lp.stained_only`, assign_class_hbac). The large-Pro rule used stain only to decide whether to switch on, then converted every Pro-like candidate. In EN688 C10N19 (633 candidates) that took a tail of 234 events toward the BL1 floor (stain median −0.67, none hand Pro, 114 in the hand bacteria gate), so Pro spread from BL1 −1.9 to −0.9 against hand Pro at −1.1 to −0.9. Now only candidates stained above `lp.min_stain` (−0.5) become Pro; the rest are unassigned, not Euk.

Held-out SYBR runs against step 15 (scratch test, 176 runs, not the full baseline): 15 runs change, all to unassigned. EN688 C07N11 and C10N19: 301 wrong Pro removed, no hand Pro lost; C10N19 8,200 -> 6,100 Pro per mL (CHL run 6,066 hand, 7,144 auto). 13 deep-Pro runs: 207 Pro removed, 138 of them hand Pro (of 11,232; AR38 C12N15 47 of 4,165). Per-event cutoffs from −0.6 to −0.9 kept at most 106 of those hand Pro and let back up to 259 wrong Pro in the EN688 runs, so the rule's own −0.5 is kept. The EN688 runs still have 157 wrong Pro, stained just above the cut.

## Step 17 results (2 Dec 2026)

**Shallow Euk chl gap where the Euks below it are smaller** (`euk_gap_frac_shallow`, `euk_gap_shallow_size_below`, `euk_gap_shallow_window`; assign_class_v2). In EN727 25Jan2025(5) Sample(28) the chl distribution of small no-PE particles has a clear trough at BL3 0.57 between the trigger pile and the Euk peak, but its density is 24% of the Euk peak, so the 10% gap test failed and 400 Euks stayed below it (325 old-class unassigned). The trough is filled by the pile's tail. A gap may now be as shallow as 30% of the peak when the Euks below it are smaller than those up to 0.5 above it by more than 0.5 in median size (EN727 0.61–0.72). Small Euks on the chl–size line and low-chl clusters of the same size are kept: HRS2303 05May2023 (0.0; 400 old-class Euks per file at a plain 0.3 depth), TN368 preserved C81N18 (0.33; 360 hand Euks), HRS2303 04May2023(6) (0.39).

Live hold-out (T, L1, L2: 300 files, plus Sample(28)): 6 files change, all EN727; 1,352 Euks unassigned (old class: 1,209 unassigned, 142 Euk, 97 of them in Sample(28)). Preserved hold-out (345 CHL and Pro runs): no change. A plain depth of 0.3 without the size test changed 24 live files (1,631 old-class Euks removed) and TN368 C81N18 (789 hand Euks).

## Step 18 results (3 Dec 2026)

**Syn clumps whatever the catch-all neighbours** (`syn_clump_any_neighbour_min_PE` 0.3; assign_class_v2 catch-all). The catch-all made Syn clumps only from events whose nearest neighbours were cryptos. Events on the Syn line with several Syns' PE whose neighbours were Syn or Syn on particle failed those classes' rules (too large for Syn; not a Syn on particle) and stayed unassigned, leaving a gap between Syn and the clumps. TN368 preserved(1) C02N12: 58 such events at ~1-8 Syns' PE (median ~3.4), between Syn and the file's 14 clumps (~13 Syns' PE); neighbours 32 Syn on particle, 15 Syn, 10 crypto. Now an unassigned event that meets the class-11 rules, with PE (GL2, BL2-estimated where GL2 saturates) more than 0.3 log10 above the file's Syn median, is a Syn clump. Below that floor, one Syn's PE on a large particle stays Syn on particle or unassigned.

Hold-outs (old vs new, every change is unassigned -> 11; nothing else moves):

| PE floor | Live events (files) | Preserved events (runs) |
|---|---|---|
| 0.15 | 9,700 (347) | 13,603 (300) |
| **0.30** | **8,537 (344)** | **11,536 (299)** |
| 0.45 | 7,175 (339) | 9,105 (292) |
| 0.60 | 5,534 (330) | 6,623 (277) |

At 0.3, live old classes: 6,516 unassigned, 1,251 Syn, 274 + 465 crypto; preserved hand: 10,566 none, 830 Syn, 101 Euk, 39 PE euk (the hand gates have no clump class; 12 of the 14 existing C02N12 clumps are hand none). In the plots (output/clump_any_neighbour.png) the new clumps lie on the Syn PE:chl line, ~1 log larger than Syn: in summer live files (EN668, EN706) the large, bright end of the Syn cloud, cut from Syn only by the Syn size limit; in MVCO MV418N02 and TN368 C02N12 between Syn and the existing clumps. Clumps have their own table column, so Syn and crypto counts do not change.
## Step 19 results (3 Dec 2026)

**Shallow Euk chl gap up to 0.45 of the peak** (`euk_gap_frac_shallow` 0.3 -> 0.45; the size test is unchanged). EN727 25Jan2025(5) Sample(27) had no Euk chl gap: the trough between the trigger pile (BL3 -0.28) and the Euk peak (1.02) is at 0.58 with density 0.40 of the peak, filled by a noise burst about twice that in Sample(28). The size test passed easily (Euks below 0.69 smaller in median than those above). 841 small, dim Euks ran out of the Pro-like noise cloud (flag 4, 9,938 events; run without Pro settings) up to the Euk minimum size, with high chl:size; only 25 fit the class-10 box. In files like 24Jan2025(14) Sample(14) (trough 0.11 of the peak, no gap) the Euks' lower edge is set by the chl:size cut and empty space: the noise there lies left of the Euk size limit or at low chl:size.

Hold-outs (0.3 vs 0.45): live 363 files (T, L1, L2, R, plus EN727 Samples (14), (27), (28)): only Sample(27) changes, gap found at 0.58, 854 Euks removed (median size 0.3 below Syn; old classes 665 unassigned, 189 Euk, between the old fixed BL3 cut 0.5 and the gap). Preserved 345 runs: no change.

## Step 20 results (6 Dec 2026)

**High-PE crypto route needs GL2:GL3 near or below Syn** (`crypto_loose_max_dG` 0.1, new; assign_class_v2 crypto spectrum). Events with more than 10 Syns' PE keep the median-relative BL2:GL3 cut, so unsaturated high-PE cryptos within the Syn spectral spread stay crypto. Where the file's Syn are two pigment types, that cut falls between them, and Euks holding many type-2 Syns' PE passed it. AR92 preserved(2) C21N19: 32 class-4 events at BL2:GL3 -0.42 and GL2:GL3 +0.18 relative to Syn, where the run's cryptos sit at about -0.5 in GL2:GL3; hand Euk 17, none 13, HighP 2. Now the high-PE route also needs GL2:GL3 no more than 0.1 above the Syn median, where GL3 is usable and GL2 unsaturated. C21N19: 29 of the 32 leave crypto (16 Euk with Syn, 9 unassigned, 4 Syn clump).

Hold-outs (rule off vs on):

| Cut | Live events (net vs old classes) | Preserved events (net vs hand gates) | Preserved crypto lost (in hand HighP/LowP gates) |
|---|---|---|---|
| 0 | 113 (-3) | 152 (+9) | 89 (22) |
| **0.1** | **3 (0)** | **135 (+11)** | **80 (20)** |

At 0 the live changes were mostly real cryptos just above the Syn median (83 crypto -> Euk with Syn, 44 old-class PE euk). At 0.1, preserved: 59 crypto -> Euk with Syn (hand none 38, Euk 14, PE euk 7), 17 -> unassigned, 4 -> Syn clump; 46 unassigned -> Euk and 4 -> Syn where the run's references moved (EN706 C09N13, EN688 C10N21). The 20 hand-gated cryptos still lost sit above the Syn median + 0.1; preservation can raise a crypto's GL2:GL3, so they may be real. Classifier tag 2026-12-06a.

## Step 21 results (6 Dec 2026)

**Preserved Euk with Syn above every Syn spectrum is class 6** (`euksyn_pe_shift`, preserved only; `euksyn_pe_shift_min_dG` 0.15; assign_class_v2 after the Euk-with-Syn post-steps). Survey of class 5, GL2:GL3 relative to the file's Syn: live (360 files, 39,786 events) 94% inside the Syn 1-99% range, 1.0% above the 99th percentile, median -0.00; preserved (255 runs, 6,104 events) 42% inside, 50% above, median +0.15, PE:chl -0.79 against live -1.33. Euk with Syn carries Syn's spectrum; above it is the class-6 signature, where the cluster test (one compact population) did not take the events. Now class 5 in preserved runs with GL2:GL3 above the run's Syn 99th percentile and at least 0.15 above its median, GL2 unsaturated and meeting the class-6 rules, is class 6. Where GL3 is near its floor the ratio uses GL3 raised to the usable level, a lower bound (EN617 preserved(2) C35N02: half of class 5 had GL3 near the floor; 178 of 430 move, 139 without the lower bound).

Hold-out (preserved CHL and PE runs, rule off vs on): 1,957 of 6,099 class 5 -> 6, nothing else changes; class 6 1,950 -> 3,907. Hand gates of the moved events: HighP 170, LowP 327, Euk only 292, none 1,168. Scored against the hand gates (class 5 counts as PE euk, 6 as Euk) the change is net -205.

The hand gates put preservation-shifted Euks in PE-euk gates:
- **AR38 cast 5 (L4, 21 Sep 2019; no underway data on AR38):** the class-5 group at 7 m (C05N11, 116) and 12 m (C05N09, 54), mostly hand HighP, matches the 29 m run's accepted class-6 cluster (C05N05, 113, 3 hand HighP) in GL2:GL3 (+0.25/+0.26 vs +0.21 relative to Syn), PE (+0.5-0.7 vs +0.4), chl (+1.45 vs +1.51) and size (+1.6-1.8 vs +1.56); the runs' cryptos sit at GL2:GL3 -0.62 to -0.74. The cluster test failed at the surface because dimmer class-5 events, moved to Euk later by the Euk-with-Syn PE floor, widened the spread (PE:chl robust SD 0.40 and 0.27, limit 0.18). The rule moves 93 and 45 there.
- **AR99 C02N16 (2.2 m; 34 moved, 23 hand LowP), three underway files 2 min apart:** events of the moved events' size and chl are Euks (21-33, GL2:GL3 -0.6 to -0.7 relative to Syn) and high-PE cryptos (14-24, about -0.7); none above the Syn spectrum. In the preserved run the same box has 27 cryptos (GL2:GL3 -0.83, spectrum intact) and 24 class 6, 9 Euk, 17 unassigned: class 6 takes the place of the underway Euks.
- **EN617 C35N02 (13.6 m), three underway files:** preserved Euks of that size and chl sit at GL2:GL3 +0.17 relative to Syn against -0.37 underway, PE about 1.3 log higher; the moved events (+0.24) are the top of that shifted population, and no underway event there is above the Syn spectrum. A third of the underway events there are Euk with Syn (Syn spectrum) against 12% class 5 preserved, so some moved events may be Euks carrying Syn whose spectrum the Euk's own raised signal pulled up; crypto in neither case.

Classifier tag (assign_class_discrete) 2026-12-06b; live files unchanged.

## Step 22 results (7 Dec 2026)

**Wider Syn on particle for events left unassigned** (`synpart_wide`, new; assign_class_v2 after the catch-all; live and preserved). AR77 12Oct2023(9) Sample(24) had about 160 unassigned events with Syn's spectrum and PE:chl, about 2.2 log larger than Syn, chl +0.5 and PE +0.3 above Syn (median) and chl:size -0.16 (Syn 1.07, clumps 0.46): one to several Syns' pigment on a large detritus-like particle, outside the Syn-on-particle chl window. A first version applied the wider window to all events and moved about 24k (about 9.8k Syn and 5-6k clumps to class 8); rejected. The committed version takes only events still unassigned after the catch-all, with chl:size below the detritus cut.

Settings tested (PE:chl tolerance, chl above Syn, margin below the Syn chl-size trend): A [0.5 1.0 0.15] and B [0.7 1.5 0]. Sample(24): A 54, B 28 more; no other class changes.

| Hold-out | Setting | Events to class 8 | Files | Reference of the moved events |
|---|---|---|---|---|
| Live (360 files) | **A** | **3,633** | 336 | old classes: 3,585 unassigned, 35 high-PE crypto, 10 Syn, 3 low-PE crypto |
| Live | B | 6,247 | 345 | old: 6,104 unassigned, 74 high-PE crypto, 38 low-PE crypto, 31 Syn |
| Preserved CHL (176 runs) | **A** | **11,104** | 172 | hand gates: 11,038 none, 57 Syn, 9 Euk |

Every change is unassigned -> 8. In preserved CHL runs class 8 rises from 31,408 to 42,512 (35%) and more than doubles in 23 runs. EN655 C03N13 (52 -> 229): the new events sit at size -0.23 (Syn -1.31, existing class 8 +0.05), GL2 -0.14 (Syn -0.20), PE:chl +0.15 (Syn +0.02), chl near the trigger floor, on the Syn spectrum line; they continue the existing class 8 toward Syn's size, apart from Euk with Syn, class 6 and the clumps. The hand gates have no Syn-on-particle gate. Setting A committed. Classifier tags 2026-12-07a (v2 and discrete).

## Step 23 results (7 Dec 2026)

**Crypto PE floor, small-group PE split and saturation guard** (assign_class_v2 crypto section; live and preserved).

- **Floor** (`crypto_min_PE_syn_prc` 1): unsaturated crypto-type events with PE below the file's 1st-percentile Syn PE leave crypto. AR77 13Oct2023(8) Sample(1) had dim events with less than one Syn's PE in the crypto group.
- **Small split** (`crypto_split_small`: min_n 8, min_sep 5, max_gap 0.2): with the floor, AR77 Sample(1) has a clear low-PE group of 10 beside 194 (sep 7.7, gap 0.06), rejected before only by `crypto_min_group_n` 15.
- **Saturation guard** (`crypto_split_sat_margin` 0.1): the small-split rule also passed AR61B 11Nov2021(7) Sample(39), where the low centre (0.90) sat at the GL2 ceiling (0.95) and 178 bright cryptos went low-PE. With saturated events in the fit, a split whose low centre is within the margin of the saturation PE is rejected.

| Hold-out | Events changed, floor + small | + guard | Guard alone | Crypto (3+4) | Low-PE crypto (3) |
|---|---|---|---|---|---|
| Live (360 files) | 1,113 | **935** | 0 | 44,515 -> 43,909 | 9,094 -> 8,997 (9,175 without guard) |
| Preserved (255 runs) | 481 | **481** | 0 | 18,062 -> 17,839 | 6,455 -> 6,357 |

- Live: the guard removes the AR61B-type false splits (4 -> 3 with old class unassigned: 144 -> 10; with old class 4: 59 -> 16). Floor effects: about 240 high-PE crypto -> unassigned (old unassigned), about 160 crypto -> Euk (old crypto), 128 unassigned -> Euk (old Euk).
- Preserved: 30 hand-gated low-PE cryptos -> unassigned (loss), 36 unassigned -> Euk (hand EukOnly, gain). 177 of the 481 are EN720 C07N06 Pro -> unassigned (90 hand Pro, 87 not), a large-Pro method flip about neutral against the hand gates (Pro stability shelved).

Committed with all three on. Classifier tags 2026-12-07b (v2 and discrete).

## Shelved: Pro seed sensitivity (7 Dec 2026)

**Trigger.** In the step 23 preserved hold-out, 177 Pro events in EN720 C07N06 (about 25k Pro) went to unassigned: the large-Pro step switched from its fixed boundary (551 events) to the group fit (366), set off indirectly in the floor run (the floor itself removes no Pro events). 90 of the 177 are hand Pro and 87 are not, so agreement with the hand gates is about unchanged; they sit on the small, dim edge of the Pro cloud. That led to a seed sensitivity test of the main mixture fit (fitgmdist, K 3-9 by BIC, 10k subsample) across the live hold-outs.

**What flips.** Pro is the class that changes with the seed. Large Pro (the event-level route) is stable: 427 changes in a perturbation test of its pool, and only 1 of 102 files with more than 50 changes. The component-level Pro naming is not stable. It tests each candidate component against the Syn components (`pro_max_sd_BL3` 0.4 compactness, size and chl:size limits), and seed flips come from three mechanisms:
- the Syn reference is contaminated when a Syn component takes in other events;
- the compactness test sits on a knife edge: AR38 C14N03 seed 1 had BL3 SDs 0.43 / 0.54 against 0.39 / 0.35 for other seeds;
- Pro merges with the background: AR95 Pro(16) seed 4.

Flips go with a high unassigned fraction (Spearman 0.64 across files) and with few Syn. They are not clearly a nearshore or detritus effect. No existing QC flag catches them.

**Tried and rejected** (scratch only, not committed):
- **Event-based Syn reference** (Syn events in place of Syn components for the Pro limits):
  - live: AE2426 08Nov Pro(7) lost all 3,775 Pro;
  - preserved: -623 hand-Pro matches (TN368 C62N13, AR61B C09N20, EN688 C03N19), plus false Pro in EN649 C21N05 and EN627 C26N03 / C03N03.
- **Capped component reference:**
  - live: no change;
  - preserved: the same -623.
- **Conclusion:** the Pro limits are calibrated with the large Syn components included. Changing the reference would need retuning the limits.
- **Event-level Pro recovery** (extending or re-coring a named Pro group with edge-dependent chl limits), large-Pro changes and a new QC flag for Pro mixed with noise: not pursued.

**If reopened:** retune the Pro limits against the event-based Syn reference on the preserved hand-Pro runs, or soften the compactness test (a margin or a second look near 0.4) rather than replacing the reference. The useful test is the seed sensitivity run (8 seeds, parfor) on the live hold-outs. Each seed refits the mixture (the fit cache keys on the generator state), but repeat runs of the same seeds after a Pro rule change reuse the cache.

## Step 24 results (7 Dec 2026)

**Crypto PE floor only where there is a PE gap** (`crypto_floor_gap_max` 0.5; assign_class_v2 crypto section, live and preserved). Step 23's floor (Syn 1st-percentile PE) cost 30 hand LowP cryptos in preserved runs, 26 of them in EN627 C03N03 (17) and AR99 C02N16 (9). There the Syn PE spread is narrow, the floor falls inside the low-PE cloud and cuts its dim tail, which continues the cloud without a gap. The floor now applies only when the PE density between the below-floor events and the rest of the unsaturated crypto group dips to `crypto_floor_gap_max` of the lower peak (`pe_gap_ratio`, bandwidth `crypto_pe_gap_bw`). One decision per file.

Tested against step 23 on the hold-outs ("net" = change in events agreeing with the reference: hand gates for preserved runs, with 3, 4 and 5 pooled as PE euk; old classes for live runs):

| Setting | Preserved changed | Preserved net | Hand LowP as class 3 | Live changed | Live net | Old low-PE crypto as class 3 |
|---|---|---|---|---|---|---|
| Floor lowered 0.1 log10 | 82 | -25 | +17 | 181 | -33 | -13 |
| Floor lowered 0.2 | 119 | -34 | +29 | 344 | -30 | +27 |
| **Gap rule 0.5** | **93** | **+3** | **+34** | **269** | **+20** | **+66** |
| Gap rule 0.3 | 181 | -62 | +37 | 344 | +1 | +65 |
| Floor off | 483 | -151 | +35 | 984 | -303 | +62 |

Lowering the floor brings back the separate dim events along with the cut tail; the gap rule keeps the floor where they are separate. Gap ratios: EN627 C03N03 0.62 and AR99 C02N16 0.54 (floor not applied; low-PE crypto 68 -> 88 and 211 -> 220), AR77 13Oct2023(8) Sample(1) 0.32 (floor applied, 7 removed, split 10 / 194 as in step 23). AR99 sits close to the threshold. EN720 C07N06's 177 Pro (step 23) are unchanged. One file per hold-out run failed on a fit-cache write collision between parallel runs (EN655 C11N14 preserved, EN727 25Jan2025(2) Sample(8) live). Classifier tags 2026-12-07c (v2 and discrete).

**Re-scored with the official hand convention (7 Dec 2026).** The step 23 and 24 scoring scripts gave the LowP gates priority over the Euk gate. Official scoring counts an event in both the Euk gate and a PE-euk gate as Euk. This matters because `LowP_Euk_plus` is a broad gate: 136 of the 255 preserved hold-out runs use it, and 50,588 of its 56,768 events are also in the Euk gate. Re-scored on all 255 runs (net change in events agreeing with the hand gates, 3, 4 and 5 pooled as PE euk):

| | Step 23 vs before | Step 24 vs before | Hand LowP as class 3, step 23 | Hand LowP as class 3, step 24 |
|---|---|---|---|---|
| LowP over Euk (scripts above) | +151 | +154 | -35 | -1 |
| Official (Euk over PE-euk) | +172 | +159 | -27 | 0 |

Under the official convention step 24 still undoes the step 23 loss of hand LowP-only cryptos (-27 -> 0). It is 13 events below step 23 in net agreement, from dim-tail events that the hand gates put in both the Euk gate and `LowP_Euk_plus` and that step 24 keeps as crypto; the hand gates are ambiguous for those. Step 24 kept.

EN720 C08N09 (preserved CHL): 327 `LowP_Euk_plus` events (325 also in the Euk gate) that v2 does not call crypto are Euks by spectrum (BL2:GL3 -0.75 relative to Syn, as v2 Euks; v2 cryptos -1.19; PE:chl -2.22, v2 Euks -2.30), larger and brighter than the file's other Euks. v2 calls 271 Euk and leaves 56, the largest, unassigned. No disagreement under the official convention.

## Step 25 results (8 Dec 2026)

**Catch-all junk group in PE runs** (`pe_catchall_group`; assign_class_discrete, preserved PE runs only). In PE-triggered runs v2's catch-all gives the top of the low-chl particle cloud the Syn of its neighbours. The fixed `pe_catchall_syn_min_chlSSC` cut (0) removes only the part of the cloud below chl:size 0. For the smallest particles chl:size stays above 0 even with chl near the noise, so the cloud reaches chl:size 0.7. EN617 preserved(1) C17N17 PE: 9,372 catch-all "Syn" next to 12,074 main-rule Syn. They are about 0.8 log10 below the Syn chl-size trend, with GL2:GL3 0.52 against 0.34 and BL2-GL2 -0.34 against 0.02. 76% have no chl pulse width (chl below the width threshold), and the review frame shows a block with straight edges at low chl. Only 8 are hand-gated.

Cuts on the Syn's own range do not work, because real dim Syn below the main-rule Syn also come from the catch-all. In EN668 C002N17 the main rule gives 3,384 Syn and the catch-all adds 18,062, of which 17,769 are hand-gated. Over the 96 PE hold-out runs (plus EN617 C17N17), catch-all Syn were cut on chl or PE against the main-rule Syn ("other" = catch-all Syn not hand-gated):

| Cut on catch-all Syn | Hand Syn removed | Other removed |
|---|---|---|
| chl below main-rule Syn minimum | 7,400 | 5,800 |
| chl below main p5 | 32,300 | 13,900 |
| PE below main p1 | 10,300 | 3,900 |
| chl more than 0.65 below the Syn trend median | 7,300 | 8,600 |
| chl pulse width 0 | (near-perfect in C17N17) | depends on each cruise's width threshold; not used |

The cloud differs as a group, so the rule works on groups. Three groups are fitted to the catch-all Syn plus up to 4,000 main-rule Syn in [chl minus the Syn chl-size trend, GL2:GL3], both relative to the main-rule Syn medians. The lowest-chl group is cut (its catch-all events unassigned) when all of these hold:
- its centre is at least 0.6 below in chl and at least 0.12 above in GL2:GL3;
- at least 80% of its events are catch-all;
- at least 40% have chl area/height below the main-rule Syn 5th percentile.

A second group between it and the main Syn is cut when it is at most 0.3 below, at least 0.15 above in GL2:GL3, 80% catch-all and 40% poor shape. This catches the upper part of the same cloud when the fit splits it (EN720 C16N19 and EN617 C17N17 only; elsewhere the third group has GL2:GL3 at most +0.10). Main-rule Syn are never cut. A one-dimensional chl dip test missed EN720 C16N19, and a separation test (Ashman D >= 2) missed both large clouds.

EN668 July2021 C021N21 has a 657-event low group: BL3 median -1.11, 54% with no chl pulse width, GL2:GL3 about +0.12 and BL2-GL2 about -0.3. 435 of those events are in the hand Syn gate. The group was judged junk (8 Dec 2026), so the rule takes groups the hand gates took in.

96 PE hold-out runs: the rule applies in 24 and cuts 24,724 catch-all Syn, 3,546 of them hand-gated (0.17% of 2.10 million hand Syn). The share of runs with auto/hand Syn within 20% is unchanged (0.96). Largest cuts: EN720 C16N19 9,176 (hand 1,024), EN617 C17N17 9,294 (hand 8), TN368 C61N24 579, EN617 C21N20 455, EN644 C09N18 427, EN668 C021N21 419 and 311. Largest hand loss for one run: EN668 C015N18, 227 of 1,951 (a separate low-chl group of the same kind). Near misses with a similar look (EN706 C06N10, EN668 C018N14) stay, so the line is somewhat arbitrary. Cut events are unassigned without a flag of their own. Classifier tag assign_class_discrete 2026-12-08a.

## Step 26 results (8 Dec 2026)

**Crypto red cut at the file's own valley** (`crypto_red_valley`; assign_class_v2, live and preserved). The red-shifted crypto group (class 3 by spectrum) usually sits near BL2:GL3 -0.88 relative to the Syn, well below the fixed cut at -0.70. On EN617 (2018) and TN368 (2019) it sits near -0.71, so the fixed cut split one group into low-PE and high-PE halves (EN617 preserved C05N06 pro and C02N01 CHL).

The rule looks for a dip in the BL2:GL3 density of the unsaturated, usable crypto-type events (bandwidth 0.03) between -0.80 and -0.50:
- a dip no more than 0.3 of the lower side peak, with at least 10 events each side, becomes the cut;
- with no dip (no minimum below 0.6 of its side peak), a compact group (robust SD 0.1 or less) with its median within 0.1 of the fixed cut goes whole to its median's side.

A first version that took the lowest point in the window, without a side-peak ratio, cut at the window edge. A wider window (to -0.55) and no no-dip guard sent TN368 C02N12's group to high-PE although its dip sits at -0.54 (ratio 0.305, just over 0.3): it keeps the fixed cut.

Preserved, 346 hold-out runs: 20 runs change, 289 events, hand agreement +65 events.

| Route | Hand agreement |
|---|---|
| Valley cut | +5 |
| Whole group to low-PE | +47 |
| Whole group to high-PE | +13 |

EN617 C05N06 pro: low-PE 94 to 197; C02N01 CHL: the split group goes whole to low-PE (64).

Live, 360 underway files against their current class files: 46 files change, 163 events; the valley cut is used in 106 files and the no-dip rule in none. Agreement with the old classes: class 3 7,086 to 7,078, class 4 26,410 to 26,434 (net +16; 24 files worse, 20 better, largest loss 19 events). Classifier tags assign_class_v2 2026-12-08a, assign_class_discrete 2026-12-08b.

## Step 28 results (8 Dec 2026)

**Pro in runs without Pro settings: chl spread limit** (`pro_eukrun_max_sd_chl` = 0.15; assign_class_v2, live only: `pro_in_euk_runs` is off in discrete_config). The Pro-in-Euk-run test told the trigger-noise pile from cells, but a diffuse spread of no-PE background events also passed as cells. In the live held-out files 55 runs without Pro settings had at least 100 such Pro. In 43 of them they are the top of a Pro cluster cut by the chl trigger (robust chl SD 0.03-0.14: AR39B 6-8 Oct 2019, AR70B 17 Nov 2022, AR79 8 Nov 2023, EN644 and EN706 summer, the AR95, AE2426 and HRS2609 Euk runs). In the rest they are scattered background with no cluster (0.15-0.26: AR79 12Nov2023(3) Sample(7), HRS2303 2May2023(3) Sample(9), AR43 Mar, EN712 Feb, AR70B, AR78, AE2426 Sample runs). Above the limit the events stay as they were.

- Live held-out: 34 runs lose 52-488 "Pro", all without Pro settings, none a trigger-cut cluster; pass rate T 0.70 (same), L1 0.40 to 0.43, L2 0.69 to 0.73. EN712 12Feb2024(17) Sample(9) (SD 0.14, 101 Pro) keeps its Pro.
- Paired Euk/Pro runs: AE2426 (59 Euk runs) unchanged, ratio 0.92; AR95 (731) ratio 0.95 unchanged, 115 Euk runs on 18-19 Oct lose 20-49 Pro per 1e5 volume units, and their neighbouring Pro runs have no Pro.
- Side effect: left unassigned, these events can open the Euk chl:size cut's pile gate. AR78 25Oct2023(6) Sample(35): pile peak 0.59 to 0.21 above the edge, 183 low-chl Euks cut (flag 5; about 120 old-class Euk). Euk drops of 1-183 in 10 runs, agreement up in all but two (changes under 0.001). Figure: output/examples/ar78_25oct_sample35_pro_spread.png.

Also tested, not adopted: `pro_min_size_below_syn` 0.05 and 0 (Pro scatter study, recommendation 2). Live held-out: 1-2 events change in 300 files (the Syn-sized-part rule already keeps split Pro clusters). Preserved (302 runs): at 0.05 3 runs change by 1-5 events; at 0, 13 runs change both ways (AR61B C10N04 and HB1907 C11N06 better; EN688 C05N24 at 4.8 m gains 94 false Pro, EN655 C10N16 at 1.4 m loses 113 Euks). Summer near-surface (Jun-Sep, 20 m or less, 67 runs): median Pro classifier/hand 1.07 at 0.10 and 0. Kept at 0.10.

Classifier tag assign_class_v2 2026-12-08c (assign_class_discrete unchanged: the rule is off there).

## Step 29 results (8 Dec 2026)

**Pro size spread judged from the side away from the trigger** (`pro_sd_one_sided`, size only; assign_class_v2, live and preserved; Pro scatter study, recommendation 3). Where a component's mode lies within `pro_sd_trunc_win` (0.4) of the SSC edge, the trigger cuts its lower side and its robust size SD comes out too small, so a broad group passes `pro_max_sd_size`. The size spread is now also taken from the events above the mode (1.4826 x their median distance from it), and the larger of the two is used, so the test only tightens.

- Live held-out (300 files): one changes, HRS2609 19Aug2(5) Pro(8), 579 false Pro removed (old classes 0), agreement 0.900 to 0.969.
- Preserved (302 CHL and pro runs): SG2105 C02N14 Pro 1,354 to 356, C13N22 165 to 0, TN368 C16N14 949 to 0 (hand 0 in all three); AR39B C13N11 32,300 to 31,460 (hand 31,372). No other run changes.
- Worst-truncated runs from the scatter study (AR92 17Aug Pro(3) x16, HRS2609 15Aug Pro(7) x10 and Pro(11), AR39B C14N07, EN627 C17N08): no change.

Also tested, not adopted: the same for chl (`pro_sd_one_sided_dims` = [1 2]). AR82A 09Apr Pro(1) lost 436 Pro (265 old-class Pro): the trigger-cut bottom slice of the Pro cluster got a component of its own, and its upper side is the cluster's tail, so its one-sided chl SD rose from 0.33 to 0.47, over `pro_max_sd_BL3`. EN649 C21N05 gained 513 false Pro: a broad candidate rejected for its size spread was named Euk instead, and the wrapper's Euk-component Pro step took it. Figures: output/examples/ar82a_09apr_pro1_onesided.png, en649_c21n05_onesided.png, hrs2609_15aug_pro11_onesided.png.

Classifier tags assign_class_v2 and assign_class_discrete 2026-12-08d.

## Step 30 results (8 Dec 2026)

**Two-dimensional crypto split** (`crypto_2d`; assign_class_v2, live and preserved). In several EN617 preserved runs the low-PE and high-PE cryptos are two clear clouds in [BL2:BL3, PE], but the current rule got them wrong:
- C05N06: the PE split found the groups (separation 3.5) and was rejected on its density gap (0.89), because the high-PE group runs diagonally and its lower tail overlaps the low-PE group in PE.
- C01N01: the gap was 0.52 against the 0.5 limit.
- On BL2:GL3 the two groups lie side by side and the red cut ran through the low-PE group.

Tests on the crypto features of the 345 preserved hold-out runs (142 with hand crypto: 5,831 low-PE, 6,027 high-PE events; the current rule agrees on 8,980):

| Variant | Change in agreement |
|---|---|
| General two-group fit replacing the split, BL2:GL3 / BL2:BL3 | −486 / −257 (−7 / −141 with a separation test) |
| Same, pile values left out, 1–3 groups by BIC | −287 to −526 |
| Better axis per run, chosen with the hand gates (ceiling) | +127 |
| Axis with the deeper gap per run | +29 to +100 |
| Fallback only where the PE split is rejected, BL2:BL3 | +187 |
| Boundary reassignment only, BL2:BL3, r 0.5 | +111 (1 run worse) |
| Fallback + boundary, BL2:BL3 | +239 |
| Same with PE:size as the axis | −197 to +205 (fallback alone on PE:size −305) |

A heavier weight on the spectral axis in the boundary step did no better than equal weights. BL2:BL3 beat BL2:GL3 and PE:size in every comparison.

The first version assigned the fallback's events by mixture membership. On the 360 live hold-out files it lost 673 events against the old classes, all from the fallback (−1,037; boundary step +364). It failed in two ways:
- A tight group inside a wide one took a band in the middle: the unsaturated events piled under the GL2 ceiling (AR61B 11Nov2021(7) Sample(39), −219), or one high-PE cloud (AR95 21Oct2025 AltPro(26) Euk(21), −492).
- A 3-event "low" group overrode a correct red cut (EN661 06Feb2021(6) Sample(10), −122; EN727 25Jan2025(9) Sample(28), −104).

The fallback now cuts by a straight line at the density minimum between the two fitted centres. It is not used when either side has fewer than 15 events, when the low side's median PE is 1 log10 or more above Syn, or when the low side is at the GL2 ceiling. A guard against overriding current classes that already show a 2D gap blocked EN617 C05N06 and C01N01, and is off (`current_guard`).

Results:
- **Preserved,** 142 hold-out runs with hand crypto: +263 events (32 runs better, 5 worse, worst −3). The fallback is used in 46 hold-out runs. EN655 C16N11 +185 (hand 209 low / 12 high). EN617 C05N06 506 to 749, C01N01 72 to 141, C13N13 +14, C05N02 unchanged (too few usable events). EN644 C07N09(1) PE (no hand crypto gates): the low-PE tail beyond the red cut joins the low-PE group (227 to 253 low-PE).
- **Live,** 360 hold-out files against the old classes: 144 files change (1,202 events), net +535 (94 files better, 33 worse, worst −15, AR43 11Mar2020a Sample(112)). The fallback is used in 90 files (net +155); the boundary step alone, in other files, gives +380. Class 3 total 9,076 to 10,079.

Classifier tags assign_class_v2 and assign_class_discrete 2026-12-08e.
