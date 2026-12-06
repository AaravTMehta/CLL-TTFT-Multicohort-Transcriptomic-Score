# Analysis map

**Main model: Model 4** (`models/model4_locked/`). Steps 11–14, 16 and 17 run twice: by default for Model 3 (all genes) and with `--variant composition_free` for Model 4.

One row per pipeline step: what it answers, its registration status, outputs, and whether it reproduces the recorded result. Run order = numeric order (`make all`).

| Step | Question | Status | Output | Reproduction check |
|---|---|---|---|---|
| `00_verify_inputs` | Are all inputs present and unchanged? | — | console | SHA-256 vs `config/data_manifest.tsv` |
| `01_reproduce_model1` | Does the locked Model 1 still give C = 0.7198 in GSE22762? (sanity gate) | Registered (u5fsh) | `results/01_reproduce_model1/` | exact (difference 0.0) |
| `02_develop_model2` | Model 2: best of 15 fixed configurations on GSE39671 only | Registered (Addendum 1, vepmd) | `results/02_model2_development/` | regenerated weights = `models/model2_locked` (max diff 1e-16) |
| `03_random_signature_null` | WP1: is Model 1 better than random 30-gene sets? | Registered (u5fsh) | `results/03_random_signature_null/` | **rebuilt Dec 4**; identical to Dec 2 record (A: 4/1000, p 0.005; B: 550/1000, p 0.550) |
| `04_calibration_tdauc` | WP4: calibration slope and td-AUC in GSE22762 | Registered (u5fsh) | `results/04_calibration_tdauc/` | **rebuilt Dec 4**; identical to Dec 2 record (slope 2.58, CIs 1.48–3.69 / 1.68–4.06; AUC 0.775 / 0.773 / 0.788 with identical CIs) |
| `05_cllmap_external_validation` | WP2b: Models 1–2 in CLL-map RNA-seq (n 335) | Registered (u5fsh WP2; vepmd) | `results/05_cllmap_external_validation/` | **rebuilt Dec 4**; all point estimates identical (M1 0.613, ICGC 0.602, DFCI 0.688; M2 0.624, 0.615, 0.693; Δ +0.011). Bootstrap CIs differ by ≤ 0.004 because the Dec 2 resampling order cannot be recreated |
| `08_u133ab_external_validation` | WP2a: Models 1–2 in GSE22762 U133A/B (n 31, 21 events); Models 3–4 added post hoc (untouched for them) | Registered (u5fsh WP2; vepmd) | `results/08_u133ab_external_validation/` | **rebuilt Dec 4**; C and CIs identical to the Dec 2 record (M1 0.686 (0.526–0.825), M2 0.715 (0.551–0.861), Δ +0.029 (−0.054 to +0.114)) using pooled A+B probes and all-symbol mapping. Median-split HRs differ (record 2.45 / 3.54; now 2.50 / 3.09) because the Dec 2 cut-point rule was not recorded |
| `09_cohort_characteristics` | Table 1: per cohort n, events, median TTFT (KM), median follow-up (reverse KM), platform, sample type; age, sex, IGHV, genomic lesions where recorded (CLL-map only) | Descriptive (no hypothesis) | `results/09_cohort_characteristics/` | added Dec 4 |
| `06_ighv_dependence` | WP3: does the score track IGHV (AUC) and add beyond it (LR test, ΔC)? WP3c IGHV-surrogate genes | Registered (u5fsh); Model 4 added post hoc (held-out scores in CLL-map) | `results/06_ighv_dependence/` | run Dec 4 in all four registered cohorts (GSE28654 n 89, GSE51529 n 216, GSE9992 n 60, CLL-map n 333). Deviation: GSE9992 was registered as "first array per patient" (WP0 note: 51 patients / 60 arrays), but GEO lists 60 distinct patient codes, so all 60 arrays are used |
| `07_nested_ranking` | WP5: Model 1's selection procedure fully inside each outer fold, 10 × 5 CV | Registered (u5fsh) | `results/07_nested_ranking/` | run Dec 4: C 0.664 ± 0.063 |
| `10_clinical_genomic_benchmark` | How well do IGHV, FISH lesions and mutations predict TTFT in CLL-map? | Post hoc | `results/10_clinical_genomic_benchmark/` | byte-identical to first run (Dec 4) |
| `11_multicohort_loco` | Best honest multicohort expression model (nested leave-one-cohort-out) | Post hoc | `results/11_multicohort_loco/` (+ `_microarray_only`) | byte-identical |
| `12_integrated_cllmap` | Does expression add to IGHV + genomics? | Post hoc | `results/12_integrated_cllmap/` | byte-identical |
| `13_robustness` | Within-IGHV, adjusted Cox, time from diagnosis, td-AUC, KM (plus aggregate KM tertile curves for the README animation) | Post hoc | `results/13_robustness/` | byte-identical |
| `14_lock_multicohort_model` | Lock the multicohort model by the fixed rule (default: Model 3; `--variant composition_free`: Model 4) | Post hoc | `results/14_lock_multicohort_model<_composition_free>/` | regenerated weights = `models/model3_locked` / `models/model4_locked` (max diff 1e-16) |
| `15_cell_composition` | Is the score driven by non-tumour cell content? (marker sets + rule fixed before analysis) | Post hoc | `results/15_cell_composition/` | new Dec 4 (verdict by rule: major component; tumour-intrinsic signal persists in 3/4 cohorts) |
| `16_bootstrap_added_value` | Bootstrap CIs for the gain over IGHV / IGHV + genomics (replaces step 12's approximate CIs) | Post hoc | `results/16_bootstrap_added_value/` | new Dec 4 |
| `17_heldout_calibration_tdauc` | Calibration slope, td-AUC, KM in every held-out cohort | Post hoc | `results/17_heldout_calibration_tdauc/` | new Dec 4. A second td-AUC condition (≥ 10 event-free patients after the horizon) was added after the first run gave AUC 1.000 at 5 y in GSE22762 (1 control) |
| steps 11–14, 16, 17 `--variant composition_free` | **Model 4 (main):** the same steps on the composition-filtered gene set (step 15's dropped genes removed) | Post hoc; main-model choice made after step 15 | `results/<step>_composition_free/`, `models/model4_locked/` | new Dec 4; lock created by step 14 and re-verified on every run |
| `18_published_signatures` (WP6 + post hoc) | Model 4 vs Herold PS.8, Bou Samra 20, CD6, CLL15 gene set (refit), Model 1 on the same patients; lenient and strict (WP1-style) random references; CLL-map added value and M-CLL C | Post hoc | `results/18_published_signatures/` | new Dec 4. includes Mosquera Orgueira 2019 (290 genes, refit) |
| `19_model4_checks` | Model 4 reviewer checks: (A) composition cut-off sensitivity (|r| 0.3 / 0.4 / 0.5, full nested rerun); (B) Schoenfeld PH tests; (C) paired bootstrap, procedure score vs Model 1; (D) gene biology; (E) locked specification uni_1000_p1 in plain LOCO with adjusted HR, cohort-stratified within-IGHV C and paired comparison; (F) random 1,000-gene null; (G) likelihood-ratio tests score vs genomic panel | Post hoc | `results/19_model4_checks/` | added Dec 4 after an independent audit; asserts that cut-off 0.4 reproduces steps 15/11 and that (E) reproduces step 11's plain LOCO |
| `21_reviewer_checks` | (A) composition filter chosen from training cohorts only, inside every fold (nested procedure + locked specification); (B) single-patient scoring against a fixed same-platform reference cohort; (C) partial CLL-IPI (TP53 4, IGHV 2, age > 65 1; stage and β2-microglobulin unavailable) | Post hoc | `results/21_reviewer_checks/` | added Dec 4 in response to an external review |
| `22_reviewer_checks_2` | (A) held-out score beyond the published CLL-map expression clusters (Cox LR; 10 × 5-fold CV ΔC with patient bootstrap — **exploratory**: scores generated before the splits; nested replacement = step 24); (B) beyond epitype + epiCMIT (+ clusters + IGLV3-21 R110); (C) competing risk of death without treatment (cause-specific, Fine-Gray, composite, Aalen-Johansen); (D) random-effects pooling of held-out C (τ², I², prediction interval); (E) patient overlap between GSE22762 platforms | Post hoc | `results/22_reviewer_checks_2/` | added Dec 5 (second reviewer pass) |
| `23_technical_qc` | (A) single known genes (LPL, ZAP70, CLLU1, CD38, ADAM29; fixed literature directions) and LPL+ZAP70 vs Model 4, paired bootstrap; (B) Uno's IPCW C and truncated Harrell's C at 3 and 5 y; (C) sex QC (XIST / Y genes vs recorded sex) with sensitivity; (D) duplicate-profile QC within cohorts and between the two U133 Plus 2 cohorts; (E) missing-data accounting; (F) seed stability of step 22 A (20 seed sets; exploratory, same dependency) | Post hoc | `results/23_technical_qc/` | added Dec 5 (technical audit) |
| `24_nested_added_value` | Fully nested added value of Model 4's recipe in CLL-map: outer 10 × 5-fold CV; the locked specification (uni_1000_p1, composition-filtered, microarray cohorts added) refitted inside each training fold; stacking on inner out-of-fold scores; comparators IGHV, IGHV + clusters, IGHV + genomics + age + sex, + clusters; also a score trained on the microarray cohorts only | Post hoc | `results/24_nested_added_value/` | added Dec 6 (external referee point 2); replaces step 22 A(2) and step 23 F, now exploratory |
| `25_gse22762_time_origin` | (A) internal consistency of GSE22762's GEO clock (TTT ≤ OS; follow-up by platform; patients without TTT); (B) nested LOCO and (C) locked-specification LOCO without GSE22762; (D) pooled C over the three cohorts with and without GSE22762 in training; (E) CLL-map adjusted HRs; (F) three-cohort specification on the 31 U133A/B patients | Post hoc | `results/25_gse22762_time_origin/` | added Dec 6 (external referee point 3) |
| `26_gse123075_independent_test` | Feasibility gate of the independent test planned in `prereg/ADDENDUM4_GSE123075_PLAN.md` (written and committed before any outcome-linked analysis): probe annotation coverage. Gate failed; not scored | Planned in advance (not registered) | `results/26_gse123075_independent_test/` | added Dec 6 |
| `20_readme_figures` | Summary figures (Fig 1, Fig 2) and the animated README images (`hero_loco.svg`, `hero_km.svg`) | — | `docs/figures/` | from committed results only |

## Conventions

- **Harrell's C.** Steps 01–04, 07 and 08 use lifelines (as in the locked June pipeline and the registered WP analyses). Steps 05, 06 and 10–21 use scikit-survival. The two differ only in how pairs tied on time are counted (4th decimal).
- **Addendum 2** (`prereg/ADDENDUM2.md`) was drafted and committed on Dec 3, 2026 but **never registered** on OSF, and its analyses were not run as written. Steps 15–18 cover related questions but are post hoc and differ from it (marker lists, model analysed, no multicohort random-null equivalence test). See `prereg/README.md`.
- **CV summaries.** "Fold mean" = mean C over the 50 test folds of 10 × 5-fold CV, and this is what the README figures show. Step 10 also reports a pooled out-of-fold C per repeat (`oof_mean`). The two measures are not interchangeable, so compare models on the same one.
- **Penalties** are on lifelines' scale (mean partial log-likelihood, features standardised).
- **Seeds:** 20261202 (registered steps), 20261204 (post hoc steps).

## Moved paths (Dec 4, 2026)

| Before (as cited in OSF u5fsh / vepmd) | Now |
|---|---|
| `model/locked/` | `models/model1_locked/` |
| `model2/` | `models/model2_locked/` |
| `analyses/wp00_reproduce_locked.py` | `pipeline/01_reproduce_model1.py` |
| `analyses/wp7_model2_develop.py` | `pipeline/02_develop_model2.py` |
| `analyses/common.py` | `src/cllttft/` |
| root scripts `00_…`–`12_…` | `legacy/june2026_pipeline/` |

The pre-move layout is preserved at commit `79a77b0`. Locked files were moved without edits, and their SHA-256 sums still verify.


## Two kinds of held-out estimate (Models 3 and 4)
- **Procedure (nested LOCO, step 11):** the training cohorts choose among 16 configurations, so a held-out cohort may be scored by a different configuration from the locked model (Model 4: uni_1000_p1 for GSE39671; all_2000_p10 for GSE22762 and DFCI; pca_10_p0.1 for ICGC). Honest estimate of the method. Used by steps 12–13 and 15–18.
- **Locked specification (plain LOCO of uni_1000_p1, step 19 E):** describes the published model; slightly optimistic because the configuration was chosen with all four cohorts.


## Naming
The method is called **composition-filtered** in all text. The internal identifier `composition_free` (variant name, results folders, locked-model metadata) is historical and kept unchanged because the locked Model 4 files are hashed.
