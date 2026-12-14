# Changelog

## 1.1.0 — 2026-12-13
- **GSE22762 treatment status at sampling (step 27).** The original study investigators confirmed that GSE22762 time to treatment runs from sample collection and that, for patients treated before sampling, the event is the next treatment; they provided a de-identified table of treatment status (not public, not in this repository; `make private`). With fixed scores, Model 4 gives C 0.788 in the 77 patients untreated at sampling (all 101: 0.763). Table 1 definitions (step 09) updated accordingly.
- **Manuscript figures.** Figure 2 (step 28) and Figures 1 and 3 (step 30) redrawn at 400 dpi with numbers at risk aligned to the time axis (the step 13 and 17 panels placed them at the old tick positions; no number changed).
- **Step 29.** CLL-map missing data, hazard-ratio attenuation in the same 291 patients, IGHV subgroups (mutated C 0.674, HR 2.19; unmutated C 0.551, HR 1.53; interaction P 0.063) and REML pooling of the held-out C (0.729, 0.665–0.792).
- **Correction.** Earlier manuscript drafts swapped the two IGHV-subgroup hazard ratios; the values above are correct.
- **Repository.** Steps 21, 22 and 29 renamed (`21_model4_sensitivity`, `22_marker_adjustment`, `29_cllmap_subgroups`); results unchanged. Step 20 now draws only the README animations. README, model card and analysis map rewritten; `docs/PAPER_MAP.md` maps every number in the paper to its result file. Internal planning documents and the unregistered Addendum 2 draft removed.
- Commit 5c564b4 holds the code and results behind the manuscript draft of Dec 13, 2026.

## 1.0.0 — 2026-12-04 to 2026-12-06
- Repository restructured into numbered pipeline steps, a shared package (`src/cllttft`), locked models with SHA-256 sums, `make all` / `make check`, and tests. An independent rebuild on a second machine matched every number, figure and locked model.
- Post hoc multicohort models: Model 3 (all genes) and Model 4 (composition-filtered; main model, chosen after the cell-composition analysis in step 15), with nested leave-one-cohort-out validation (steps 10–19).
- Sensitivity analyses: training-only composition filter, single-patient scoring, partial CLL-IPI (step 21); expression clusters, methylation markers, competing risk, random-effects pooling (step 22); single genes, Uno's C, sample QC (step 23); added discrimination of transported and within-CLL-map scores (step 24); GSE22762 checks and all analyses without GSE22762 (step 25).
- Independent test in GSE123075 planned and committed before outcome access (`prereg/ADDENDUM4_GSE123075_PLAN.md`); not feasible because the platform has no public probe annotation (step 26).

## 0.2.0 — 2026-12-02 to 2026-12-03
- Model 1 registered (OSF u5fsh, retrospective) and Model 2 pre-registered and locked (Addendum 1, OSF vepmd).
- Registered analyses: random-signature null, calibration and time-dependent AUC, CLL-map validation, IGHV dependence, nested ranking, U133A/B test (steps 01–08).

## 0.1.0 — 2026-06 to 2026-09
- First-generation 30-gene model (Model 1) developed in GSE39671 and validated in GSE22762 (`legacy/june2026_pipeline/`); preliminary abstract in *Am J Hematol* 2026;101(S4).
