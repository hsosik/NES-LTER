# Attune documentation index

The written documentation for the Attune processing and the v2 classifier redesign. When you add a document, add a line here.

## Instrument and calibration

- [ATTUNE_HISTORY.md](ATTUNE_HISTORY.md): instrument and processing history, 2018–2026. Narrative of optical configurations, voltages and service; a per-cruise reference table; every *Dunaliella* culture run.
- [classifier_dev/pt_transfer/CALIBRATION_SUMMARY.md](classifier_dev/pt_transfer/CALIBRATION_SUMMARY.md): how side scatter is turned into cell volume for every cruise, why, and how certain it is.
- [classifier_dev/pt_transfer/README.md](classifier_dev/pt_transfer/README.md): performance tests used as a bead transfer standard for the early cruises without FCB bead runs; details behind the calibration summary.

## Classifier

- [classifier_dev/CLASSIFIER_RULES.md](classifier_dev/CLASSIFIER_RULES.md): each class as the classifiers assign it now (live, preserved and SYBR runs), with Syn types, flags and the preserved settings that differ from live.
- [classifier_dev/README.md](classifier_dev/README.md): the v2 classifier (`assign_class_v2`). Scripts and a record of every rule change and its effects, in the order they were made.
- [classifier_dev/RETIRED_RULES.md](classifier_dev/RETIRED_RULES.md): rules removed from the code (Nov 2026): what each did, why it was left off, and the commit that still has its code.
- [classifier_dev/CLASSIFIER_REVIEW.md](classifier_dev/CLASSIFIER_REVIEW.md): the Nov 2026 code review of the classifiers and the results of each step of the work that followed.
- [classifier_dev/reports/class6/index.html](classifier_dev/reports/class6/index.html): report on class 6, a preservation shift in large Euks. Figures from the code as of Nov 2026; the rule itself is kept in the classifier README.
- [classifier_dev/SYN_TYPING.md](classifier_dev/SYN_TYPING.md): how Syn spectral types A–D are assigned: the BL2 − GL2 axis, noise in dim Syn, the per-file mixture (kept types, code 5 = ambiguous, soft counts), the window fallback, discrete samples and where results go. Figures from the classifier as of commit 9333d61 (Nov 2026).

## Reviewing classifications

- [classifier_dev/review/CRUISE_REVIEW_GUIDE.md](classifier_dev/review/CRUISE_REVIEW_GUIDE.md): how to use the cruise class review and bead review pages. The pages themselves are built on the NAS by `process_cruise`.

## Bead statistics

- [classifier_dev/BEADSTATS_HANDOFF.md](classifier_dev/BEADSTATS_HANDOFF.md): how bead statistics are computed and saved, written as a starting point for simplifying them.
- [classifier_dev/bead_design/README.md](classifier_dev/bead_design/README.md): the scripts used to design and check the bead gating. Not needed by the pipeline.
