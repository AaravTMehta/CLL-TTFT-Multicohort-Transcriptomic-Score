# Analysis steps

Each pipeline step writes one folder in `results/`. `make all` runs them in the order below; `make check` confirms that every output matches the committed version. Steps 11–14, 16 and 17 run twice: by default for Model 3 (all genes) and with `--variant composition_free` for Model 4 (main model).

**Status.** *Registered*: specified in OSF [u5fsh](https://osf.io/u5fsh) or Addendum 1 [vepmd](https://osf.io/vepmd) (Models 1–2). *Post hoc*: developed after the outcomes of all four training cohorts were known. Model 4 was chosen as the main model after step 15.

## Inputs and registered analyses (Models 1–2)

| Step | What it does | Status |
|---|---|---|
| `00_verify_inputs` | SHA-256 check of every input against `config/data_manifest.tsv` | — |
| `00b_rebuild_microarray_inputs` | Rebuilds the processed microarray inputs from the raw GEO series matrices | — |
| `01_reproduce_model1` | Sanity gate: locked Model 1 gives C 0.7198 in GSE22762 | Registered |
| `02_develop_model2` | Model 2: best of 15 fixed configurations on GSE39671; regenerates `models/model2_locked` | Registered |
| `03_random_signature_null` | Model 1 vs random 30-gene sets | Registered |
| `04_calibration_tdauc` | Model 1 calibration slope and time-dependent AUC in GSE22762 | Registered |
| `05_cllmap_external_validation` | Models 1–2 in CLL-map RNA-seq | Registered |
| `06_ighv_dependence` | IGHV association (AUC) in GSE28654, GSE51529, GSE9992 and CLL-map; added value beyond IGHV | Registered (Model 4 rows post hoc) |
| `07_nested_ranking` | Model 1's selection procedure inside each outer fold | Registered |
| `08_u133ab_external_validation` | 31-patient U133A/B test set: Models 1–2 (registered); Models 3–4 scored with locked weights | Registered (Models 3–4 post hoc) |
| `09_cohort_characteristics` | Table 1, with time origin, event, censoring and treatment status per cohort | Descriptive |

## Multicohort models and their evaluation (post hoc)

| Step | What it does |
|---|---|
| `10_clinical_genomic_benchmark` | IGHV, FISH lesions, mutations and expression clusters as predictors in CLL-map |
| `11_multicohort_loco` | Nested leave-one-cohort-out over 16 fixed configurations; held-out scores per cohort (also `--microarray-only`) |
| `12_integrated_cllmap` | Separate 200-gene expression score combined with IGHV and genomics in CLL-map |
| `13_robustness` | Adjusted Cox models, within-IGHV C, time-dependent AUC, Kaplan–Meier by tertile |
| `14_lock_multicohort_model` | Locks Model 3 / Model 4 by the fixed rule and checks the stored locks |
| `15_cell_composition` | Non-tumour cell content in the score; defines the 378 composition-linked genes |
| `16_bootstrap_added_value` | Bootstrap CIs for step 12 |
| `17_heldout_calibration_tdauc` | Calibration slope, time-dependent AUC and Kaplan–Meier in each held-out cohort |
| `18_published_signatures` | Published CLL expression signatures scored on the same patients |
| `19_model4_checks` | Composition cut-off sensitivity, proportional hazards, Model 4 vs Model 1, gene biology, locked-specification refit, random 1,000-gene null |
| `21_model4_sensitivity` | Composition filter from training cohorts only; single-patient scoring against a fixed reference; partial CLL-IPI |
| `22_marker_adjustment` | Adjustment for CLL-map expression clusters, epitype and epiCMIT; competing risk; random-effects pooling; GSE22762 patient overlap |
| `23_technical_qc` | Single-gene comparators (LPL etc.), Uno's C, sex QC (and expression-inferred sex in GEO), duplicate profiles, missing data, seed stability |
| `24_nested_added_value` | Added discrimination in CLL-map: transported score (trained on GSE39671 + GSE22762) and within-CLL-map score, over four comparators (paper Table 2 and Table S1) |
| `25_gse22762_time_origin` | GSE22762 clock checks; all main analyses repeated without GSE22762 |
| `26_gse123075_independent_test` | Feasibility gate of the independent test planned in `prereg/ADDENDUM4_GSE123075_PLAN.md`; gate failed (no public probe annotation), not scored |
| `27_gse22762_treatment_status` | GSE22762 by treatment status at sampling, fixed scores (needs the non-public investigator table; `make private`) |
| `29_cllmap_subgroups` | CLL-map missing data, hazard-ratio attenuation in the same 291 patients, IGHV subgroups with interaction test, REML pooling |

## Figures

| Step | Output |
|---|---|
| `20_readme_figures` | `docs/figures/hero_loco.svg`, `hero_km.svg` (README animations) |
| `28_figure2_km` | Paper Figure 2: `docs/figures/fig2_km_heldout_by_cohort.png` |
| `30_manuscript_figures_1_3` | Paper Figures 1 and 3: `docs/figures/fig1_heldout_discrimination.png`, `fig3_km_mcll.png` |

## Conventions

- **Harrell's C.** Steps 01–04, 07 and 08 use lifelines (as in the original Model 1 pipeline); the other steps use scikit-survival. They differ only in how pairs tied on time are counted (fourth decimal).
- **Seeds.** 20261202 (registered steps), 20261204 (post hoc steps), 20261213 (steps 27 and 29).
- **Penalties** are on lifelines' scale (mean partial log-likelihood, standardised features).
- **Rebuilt steps.** Steps 03–05 and 08 were rebuilt on Dec 4, 2026 and reproduce the recorded registered results (bootstrap CIs in step 05 within 0.004). The U133A/B probe-mapping rule in step 08 was the one that reproduced the recorded Model 1 C.

## Paths cited in the OSF registrations

| As registered | Now |
|---|---|
| `model/locked/` | `models/model1_locked/` |
| `model2/` | `models/model2_locked/` |
| `analyses/wp00_reproduce_locked.py` | `pipeline/01_reproduce_model1.py` |
| `analyses/wp7_model2_develop.py` | `pipeline/02_develop_model2.py` |
| `analyses/common.py` | `src/cllttft/` |
| root scripts `00_…`–`12_…` | `legacy/june2026_pipeline/` |

The pre-move layout is preserved at commit `79a77b0`; locked files were moved unchanged and their SHA-256 sums still verify.
