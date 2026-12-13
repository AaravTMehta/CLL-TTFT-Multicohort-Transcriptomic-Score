# Changelog

## 2026-12-13 (late) — manuscript Figures 1 and 3 at print resolution (step 30)
- New `pipeline/30_manuscript_figures_1_3.py` (in `make figures`): Figure 1 redrawn from committed results at 400 dpi (the manuscript copy was 221 dpi); Figure 3 (IGHV-mutated KM) with the x-axis set before the numbers-at-risk table (same alignment defect as step 17), y-axis from 0 and log-rank P in journal notation. P value identical to step 13 (checked in code).

## 2026-12-13 (night) — pre-coauthor review checks (step 29); manuscript draft tag
- Step 29 (new): the 2 CLL-map patients without IGHV status are the same 2 without genomic data; the score's HR with IGHV + 12 lesions + age + sex is 1.74 (1.38-2.19) in 333 patients and 1.65 (1.28-2.11) in the 291 with methylation data, so the drop to 1.39 / 1.20 comes from the added markers, not the smaller sample; IGHV-subgroup C with bootstrap CIs (mutated 0.674, 0.61-0.73; unmutated 0.551, 0.48-0.62) and per-SD HRs from the interaction model (mutated 2.19, 1.68-2.86; unmutated 1.53, 1.17-2.01; interaction P 0.063).
- Correction: earlier manuscript drafts gave the subgroup hazard ratios the wrong way round (1.53 mutated, 2.19 unmutated). The values above are correct and now come from a committed result file.
- Commit 5c564b4 (this entry) holds the code and results behind the draft sent for coauthor review.

## 2026-12-13 (evening) — manuscript Figure 2 redrawn (step 28)
- Fixed: in step 17's Kaplan-Meier panels the numbers-at-risk table was added before the x-axis range was changed, so the counts sat at the old tick positions and did not line up with the time axis.
- New `pipeline/28_figure2_km.py` (in `make figures`): same held-out risks and tertile rule; axis 0-12 years with ticks every 2 years set first; at-risk counts at those ticks; log-rank P in journal notation in each panel title. Output `docs/figures/fig2_km_heldout_by_cohort.png`; `results/28_figure2_km/figure2_km.json` holds the P values (identical to step 17) and the numbers at risk.
- Step 17 code: axis range now set before the at-risk table. No number changed.

## 2026-12-13 — GSE22762 treatment status at sampling (step 27)
- Prof. Tobias Herold (LMU Munich; GSE22762 senior author) confirmed on Dec 7 that GSE22762 time to treatment and overall survival run from sample collection, and that for patients treated before sampling the endpoint is time to next treatment. On Dec 12 he sent a patient-level table of treatment status at sampling (not public; not in this repository; `make private` with `CLL_PRIVATE`).
- Step 27 (new, post hoc): fixed scores only, nothing refitted. GPL570: 57 untreated / 7 pretreated / 6 unknown; U133A/B: 20 / 11 / 0. Restricting to untreated patients does not lower discrimination (pooled within-platform C, Model 4 clean score: all 0.763, untreated 0.788, strict untreated 0.775); subset values sit within the range of random subsets of the same size. Pretreated GPL570 patients have higher scores (Mann-Whitney p 0.004).
- 15 patients marked untreated have line of therapy >= 2 (meaning of that column awaiting confirmation); the strict definition excludes them and one free-text entry.
- Aggregate results only: `results/27_gse22762_treatment_status/gse22762_treatment_status.json`. No earlier result changed.

## 2026-12-06 (night) — manuscript planning locked
- Final paper title: "Prognostic value of a gene-expression score for time to first treatment in chronic lymphocytic leukemia: an analysis of four public cohorts" (README, CITATION.cff, docs/FRAMING.md).
- Target journal and order locked: *Leukemia & Lymphoma* Original Article (subscription route, no fees), then *European Journal of Haematology*, *Annals of Hematology*, *PLOS ONE* (only with fee assistance).
- New `docs/JOURNAL_REQUIREMENTS.md`: L&L limits (3,500 words, 150-word unstructured abstract, no figure/table/reference limit, single-anonymous review, required statements incl. generative-AI declaration, figure resolution).
- New `docs/WRITING_PLAYBOOK.md`: writing method, Results headers, process and per-section checklist.
- `docs/FRAMING.md`: word budget per section; repository anonymization no longer needed (single-anonymous review).
- No analysis code or results changed.

## 2026-12-06 — answers to an external referee (major revision, on commit 51353ed)
- Full rebuild before changes: every committed number reproduced (largest relative difference 1.4e-13).
- Step 24 (new): fully nested added value of Model 4's recipe in CLL-map; replaces the non-nested step 22 A(2) CV comparison and step 23 F seed stability (both now labelled exploratory). Nested ΔC +0.025 to +0.10 over IGHV, clusters and genomics; microarray-only score adds nothing (C 0.589).
- Step 25 (new): GSE22762 time-origin checks (consistent with sampling) and a stress test without GSE22762 (headline results unchanged; U133A/B test depends on GSE22762-trained information, C 0.590 without it).
- Step 26 (new) and `prereg/ADDENDUM4_GSE123075_PLAN.md`: independent test in GSE123075 planned and committed before outcome access; annotation gate failed, not scored. GSE123075 files added to the manifest.
- Step 09: Table 1 now lists time origin (and its source), event, censoring and treatment status at sampling per cohort; GSE22762 array cohort was 83% treatment-naive / 17% pretreated (Haematologica 2021).
- README, model card, manuscript and analysis maps, reviewer issues 20–26: three Model 4 evaluations labelled separately; cohort-level results first; "one microarray platform" (not two) in development; calibration = scale, not absolute risk; IPS-E named as the missing benchmark; mutated-IGHV result exploratory and reported with unmutated; README-number tests for steps 24–26.

## 2026-12-05 (evening) — technical audit (step 23)
- Step 23: single known genes vs Model 4 (LPL best; Model 4 +0.038 pooled, 0.011–0.069); Uno's IPCW C at 3/5 y; sex QC (2 of 335 mismatches, no effect); duplicate-profile QC (none); missing data (complete case 333/335); seed stability of step 22 A (ΔC 0.013–0.017 over 20 seed sets).
- SEPTIN10 dropped from the single-gene comparators before the final run (direction not confirmable from a source; test run gave C < 0.5); documented in the script.
- Model card: time-origin wording corrected (all cohorts from sampling; GSE22762 origin not stated in GEO).
- Chapaprieta 2025 (Blood): closed as cite-only (full text unobtainable; chromatin-based, not computable on our cohorts).

## 2026-12-05 (afternoon) — independent rebuild
- Clean rebuild on a second machine (results and figures deleted, all 20 required inputs hash-verified, `make all` 74 min): all 126 tests pass; locked models regenerate exactly; figures pixel-identical; every number matches (largest difference 1e-9, last printed digit). 32 files differ only in last-digit round-off, so the strict byte check fails off the original environment.
- New `tools/check_numeric.py` / `make check-numeric`: number-by-number check (tolerance 1e-8) for reruns on other machines.

## 2026-12-05 — second reviewer pass (step 22)
- Step 22: held-out Model 4 score beyond the published CLL-map expression clusters (statistically independent, HR 1.39–1.55 per SD, but ΔC only +0.004 to +0.010 with CIs including 0); beyond epitype + epiCMIT (HR 1.39) and all public markers together (attenuated, 1.20–1.32); competing risk of death without treatment (Fine-Gray sHR 1.67, composite HR 1.68; conclusions unchanged); random-effects pooled held-out C 0.729 / 0.741 with I² 76–81%; no patient overlap between GSE22762's GPL570 and U133A/B series.
- Corrected: Rai stage *is* in the public participants file but recorded for only 21 of 335 patients (README, reviewer issues).
- README section 8 (new), limitations 7–8; reviewer issues 7–13 (13 = Chapaprieta 2025 balance score, open); manuscript and analysis maps; README-number tests for step 22.

## 2026-12-04 (late) — answers to an external critique
- Step 21: composition filter chosen from training cohorts only (same accuracy), single-patient scoring against a fixed same-platform reference, partial CLL-IPI comparison.
- "Composition-free" renamed "composition-filtered" in all text (identifier `composition_free` kept; locked files are hashed). Genomic panel described as IGHV + 12 lesions/mutations + age + sex.
- Limitations rewritten around six reviewer issues; `docs/REVIEWER_ISSUES.md`; `prereg/ADDENDUM3_DRAFT.md` (prospective validation plan for the locked Model 4, not registered).

## 2026-12-04 (night) — README front page
- Final title: "A multicohort transcriptomic score predicts time to first treatment in chronic lymphocytic leukemia independently of IGHV status and genomic risk". Repository renamed to `CLL-TTFT-Multicohort-Transcriptomic-Score` (old URLs redirect); README, CITATION.cff, package metadata and banner updated.
- Banner now uses two real CLL blood-smear photos from Wikimedia Commons (M. A. Thompson, CC BY-SA 3.0; E. Uthman, CC BY-SA 2.0), slowly panning, zooming and cross-fading (`tools/make_photo_banner.py`; credits and license in `docs/assets/photos/ATTRIBUTION.md`). The drawn illustration and `tools/make_banner.py` were removed.
- CLAM-style header: logo (`tools/make_logo.py`), TL;DR, two animated images generated from `results/` by step 20 (leave-one-cohort-out with real held-out C; Kaplan-Meier by held-out score tertile in CLL-map), plain-language "How does it work".
- Step 13 also writes the aggregate Kaplan-Meier tertile curves (`km_tertile_curves.csv`) used by the animation.

## 2026-12-04 (late night) — computational close-out
- Independent audit (fresh reviewer): no outcome leakage; headline numbers recomputed independently and matched. Fixes from it:
  - Held-out "Model 4" numbers relabelled as the nested *procedure* estimate (configuration chosen per fold); step 19 E adds the locked specification refit without each cohort (0.642 / 0.802 / 0.726 / 0.790), with adjusted HR, cohort-stratified within-IGHV C and paired comparison with Model 1.
  - Step 19 F: random 1,000-gene null; random sets come close (locked spec at the 39th–99th percentile). README and model card now say the claim is a multicohort score, not a gene list.
  - Step 19 G: likelihood-ratio tests; genomics is not absorbed by the score (wording fixed). Section 2 now says its expression score is a 200-gene CLL-map CV model and lists the full genomic panel.
  - Composition section labelled as Model 3 (ΔC 0.026–0.098); "fixed before analysis" reworded; CI limitation, step 08 outcome-matched probe rule, Model 1 two values, broken WP1 bullet, 92nd percentile fixed.
  - Makefile: `make all` runs the post hoc block before the registered block (step 06 needs step 11's held-out risks); found by a clean rebuild with results deleted.
  - Archival Model 2 run logs moved from results/ to legacy/dec2026_model2_development_logs (they are not pipeline outputs; found by the clean rebuild).
  - CLL-map caches keyed by the input's SHA-256; `tests/conftest.py` pins tests to this checkout; manifest `used_by` regenerated from the code.
- Step 09: Table 1 cohort characteristics (n, events, median TTFT, reverse-KM follow-up, platform, sample type; age, sex, IGHV and lesions in CLL-map). README cohort table.
- Step 19: Model 4 checks — composition cut-off sensitivity (full nested rerun at |r| 0.3 and 0.5), Schoenfeld PH tests, paired bootstrap vs Model 1, gene-biology profile.
- Step 06: GSE9992 uses all 60 arrays (GEO lists 60 distinct patient codes); deviation from the registered "first array per patient" documented.

## 2026-12-04 (night) — repository audit
- Step 00b: both GPL570 inputs (GSE39671, GSE22762) are rebuilt from the raw GEO series matrices and verified (expression to 1e-15 / 1e-6, survival exact). Every input is now traceable to public raw files.
- GSE39671 described correctly as blood leukemia cells with >90% CD5+CD19+ (GEO: PBMC), not "purified".
- Step 06: each bootstrap uses its own named random stream, so adding a cohort cannot shift other intervals.
- New test `tests/test_readme_numbers.py`: every number quoted in the README is checked against `results/` (59 checks). One stale interval fixed (WP3b Model 4: +0.035 to +0.086).
- `prereg/README.md` now states the status of each file; Addendum 2 was drafted but never registered, and how steps 15–18 differ from it.
- Step 14 renamed `14_lock_multicohort_model.py` (it locks Models 3 and 4); results folders renamed accordingly.
- Data guide, analysis map (C-index conventions), model card (untouched-cohort result) and package docs updated.

## 2026-12-04 (evening) — Model 4 becomes the main model
- Steps 15–17 added: cell composition (pre-specified markers and decision rule), bootstrap CIs for the gain over IGHV + genomics, held-out calibration / td-AUC / KM.
- `--variant composition_free` for steps 11–14, 16, 17; **Model 4** locked (`models/model4_locked/`, 1,000 genes). Chosen as main after step 15 because it holds up better after adjustment (HR 1.73 vs 1.49; within M-CLL C 0.674 vs 0.644) at the same held-out accuracy.
- Steps 06 (WP3, IGHV dependence) and 07 (WP5, fully nested ranking) run as registered; `src/cllttft/geo.py` (series-matrix reader, verified to regenerate the GSE22762 gene matrix).
- Step 08 (WP2a, U133A/B) rebuilt and matching the Dec 2 record; WP3a completed in GSE51529 and GSE9992; Mosquera 290-gene set added to step 18. All registered analyses complete.
- Step 18: head-to-head with published CLL signatures (`config/published_signatures.json`).
- Shared LOCO code moved to `cllttft.loco`; step 12 saves out-of-fold risks; README banner (original illustration, `tools/make_banner.py`), badges, key-findings table.

## 2026-12-04 — v1.0 repository restructure + multicohort Model 3
- **Layout:** `pipeline/` (numbered steps), `src/cllttft/` (installable package), `models/` (locked models), `results/` (one folder per step), `docs/`, `tests/`, `legacy/`. Pre-move layout: commit `79a77b0`. Path mapping: `docs/ANALYSIS_MAP.md`.
- **Reproducibility:** pinned `requirements.txt`, `pyproject.toml`, `Makefile` (`make all`, `make check`), SHA-256 input manifest, pytest suite, no timestamps in outputs.
- **Rebuilt lost analyses** WP1 (step 03), WP4 (step 04) and WP2b (step 05) from their registered methods. They match the Dec 2 records (see analysis map).
- **Added** the Model 1 `.joblib` object (hash matches the Dec 2 `SHA256SUMS`).
- **New (post hoc):** steps 10–14. Clinical/genomic benchmark, nested leave-one-cohort-out multicohort model, integration with IGHV + genomics, robustness, Model 3 lock.
- **Fix:** CLL-map gene aliases IGJ → JCHAIN and KIAA0125 → FAM30A added for locked-model scoring (restores the registered 29/30 and 48/50 gene coverage). Multicohort steps keep the alias set Model 3 was locked with.

## 2026-12-02/03 — pre-registered analyses
- OSF registration u5fsh (Dec 2, 13:50 CT) and Addendum 1 vepmd. Model 1 hashed; Model 2 developed and locked (commit 2ffbf88). WP1, WP2a, WP2b and WP4 run (scripts lost, not committed; see v1.0). Addendum 2 drafted.
- Repository split from the HOSA poster work (tag `pre-split-2026-12-02`).

## 2026-06 to 2026-09 — first-generation model
- 30-gene ridge Cox model (Model 1), external validation in GSE22762; September 24 methods revision. Now in `legacy/june2026_pipeline/`.
