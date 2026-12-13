# Manuscript → results map (results frozen Dec 4, 2026 at commit 2faebd4; steps 24–26 and the Table 1 definitions added Dec 6, 2026 in answer to an external referee)

Freeze check: a fresh clone with `results/` and `docs/figures/` deleted, then `make all` and `make check`, regenerated every file in `results/`, `models/` and `docs/figures/` exactly (data byte-identical, PNGs pixel-identical); 101 tests passed with patient data.

Every number in the manuscript must come from one of the files below. Run `make all` to regenerate them, then `make check` to confirm they match the committed versions.
"Post hoc" = developed after the outcomes of all four training cohorts were known (see `prereg/README.md`).

## Main text

| Item | Content | Source file (key) | Step | Status |
|---|---|---|---|---|
| Table 1 | Cohort characteristics, with each cohort's time origin (and how it is known), event and censoring definitions, treatment status at sampling, sample type and follow-up | `results/09_cohort_characteristics/table1_cohorts.csv`, `cohort_characteristics.json` | 09 | descriptive |
| Fig 1 | Held-out C per cohort, **cohort-level estimates first** (pooled C with I² second), with the three evaluations labelled separately — (1) nested procedure, (2) locked specification refit, (3) final locked weights in the 31 U133A/B patients: Model 4 locked specification (step 19 E), Model 4 and Model 3 procedures (nested), locked Model 1 (Model 1 in GSE22762 from the Sept 2026 revision; see step 20) | `docs/figures/fig1_heldout_discrimination.png`; numbers in `results/11_multicohort_loco_composition_free/multicohort_loco.json` (`nested_loco`) | 11, 20 | post hoc |
| Fig 2 | Kaplan-Meier by held-out score tertile, per cohort, numbers at risk at 2-year ticks (redrawn Dec 13, 2026) | `docs/figures/fig2_km_heldout_by_cohort.png`; `results/28_figure2_km/figure2_km.json` | 17, 28 | post hoc |
| Fig 3 | Within-IGHV-mutated KM (M-CLL only; unmutated in text) | `results/13_robustness_composition_free/km_within_ighv.png` | 13 | post hoc |
| Supp Fig S1 | CLL-map: expression score vs IGHV, genomics and their combinations (10 × 5-fold CV; exploratory) | `docs/figures/fig2_cllmap_benchmark.png`; `results/12_integrated_cllmap_composition_free/integrated_cllmap.json` | 12, 20 | post hoc |
| Table 2 | **Strongest comparators, fully nested:** Model 4 recipe vs IGHV, IGHV + CLL-map expression clusters, IGHV + genomics, IGHV + genomics + clusters (ΔC, bootstrap CI) | `results/24_nested_added_value/nested_added_value.json` (`C_mean_over_repeats`, `differences`) | 24 | post hoc |
| Table 2 | Single gene LPL vs Model 4 (per cohort and pooled) | `results/23_technical_qc/technical_qc.json` (`A_single_genes`) | 23 | post hoc |
| Table 2 / text | Random 1,000-gene null | `results/19_model4_checks/model4_checks.json` (`F_random_gene_null`) | 19 | post hoc |
| S-Table | Separate 200-gene score vs IGHV + genomics (label as a separate 200-gene score, not Model 4) | `results/16_bootstrap_added_value_composition_free/bootstrap_added_value.json` (`cv_differences`: X-G, GX-G, X-I, GX-X) | 16 | post hoc |
| Text / S-Table | GSE22762 time-origin checks; headline results without GSE22762; U133A/B test with a specification trained without GSE22762 | `results/25_gse22762_time_origin/gse22762_time_origin.json` | 25 | post hoc |
| Text / S-Table | GSE22762 untreated-at-sampling sensitivity (Herold treatment-status table): n, events, C per subset, size-matched random-subset null, pooled within-platform C | `results/27_gse22762_treatment_status/gse22762_treatment_status.json` | 27 | post hoc |
| Text | Attempted independent test (GSE123075): plan and failed annotation gate | `prereg/ADDENDUM4_GSE123075_PLAN.md`, `results/26_gse123075_independent_test/feasibility.json` | 26 | planned before outcome access; not registered |
| Table 2 | Multivariable Cox HR (IGHV, TP53, ATM, tri12, del13q, NOTCH1, SF3B1, age, sex) | `results/13_robustness_composition_free/robustness.json` (`cox_multivariable`) | 13 | post hoc |
| Table 3 | Head-to-head with published signatures | `results/18_published_signatures/published_signatures.json` (`per_cohort`, `cllmap_adjusted`) | 18 | post hoc |
| Text | Untouched test (31 U133A/B patients) | `results/08_u133ab_external_validation/u133ab_external_validation.json` (`models`) | 08 | registered (Models 1–2); Model 4 post hoc |
| Text | Cell composition (all-gene score) and the composition-filtered rerun | `results/15_cell_composition/cell_composition.json` | 15 | post hoc |
| Text | Within-IGHV C, td-AUC, log-rank | `results/13_robustness_composition_free/robustness.json` | 13 | post hoc |

## Supplement

| Item | Content | Source file (key) | Step | Status |
|---|---|---|---|---|
| S-Methods | Locked models (weights, hashes) | `models/model{1,2,3,4}_locked/` | 14 | Models 1–2 registered |
| S-Table | Held-out calibration slope, td-AUC per cohort | `results/17_heldout_calibration_tdauc_composition_free/heldout_calibration_tdauc.json` | 17 | post hoc |
| S-Table | Composition cut-off sensitivity (|r| 0.3/0.4/0.5) | `results/19_model4_checks/model4_checks.json` (`A_cutoff_sensitivity`) | 19 | post hoc |
| S-Table | Proportional-hazards tests | `results/19_model4_checks/model4_checks.json` (`B_proportional_hazards`) | 19 | post hoc |
| Main/S | Locked specification held-out C, HR, within-IGHV C, paired vs Model 1 | `results/19_model4_checks/model4_checks.json` (`E_locked_specification`) | 19 | post hoc |
| Main/S | Random 1,000-gene null | `model4_checks.json` (`F_random_gene_null`) | 19 | post hoc |
| Text | Likelihood-ratio: score vs genomic panel | `model4_checks.json` (`E_locked_specification.cllmap_*.LR_*`) | 19 | post hoc |
| S-Table | Training-only composition filter | `results/21_reviewer_checks/reviewer_checks.json` (`A_training_only_composition_filter`) | 21 | post hoc |
| S-Table | Single-patient scoring with a fixed reference | `reviewer_checks.json` (`B_single_patient_fixed_reference`) | 21 | post hoc |
| Text | Partial CLL-IPI comparison | `reviewer_checks.json` (`C_partial_CLL_IPI`) | 21 | post hoc |
| Main/Table 2 | Score beyond published CLL-map expression clusters (Cox HRs; the CV ΔC here is **exploratory** — scores generated before the splits; use step 24 for ΔC) | `results/22_reviewer_checks_2/reviewer_checks_2.json` (`A_expression_clusters`) | 22 | post hoc |
| S-Table | Score beyond epitype / epiCMIT ("everything public" stress test) | `reviewer_checks_2.json` (`B_epigenetics`) | 22 | post hoc |
| S-Table | Competing risk (Fine-Gray, composite, cumulative incidence) | `reviewer_checks_2.json` (`C_competing_risk`) | 22 | post hoc |
| Main text | Random-effects pooled held-out C, I², prediction interval | `reviewer_checks_2.json` (`D_random_effects`) | 22 | post hoc |
| Methods | No patient overlap between GSE22762 platforms | `reviewer_checks_2.json` (`E_gse22762_patient_overlap`) | 22 | descriptive |
| Table 2 / text | Single known genes (LPL etc.) vs Model 4 | `results/23_technical_qc/technical_qc.json` (`A_single_genes`) | 23 | post hoc |
| S-Table | Uno's C and truncated Harrell's C at 3 / 5 y | `technical_qc.json` (`B_censoring_robust_C`) | 23 | post hoc |
| Methods | Sex QC, duplicate-profile QC, missing data | `technical_qc.json` (`C_sex_qc`, `D_duplicate_profiles`, `E_missing_data`) | 23 | QC |
| Text | Seed stability of CV ΔC (exploratory; same dependency as step 22 A) | `technical_qc.json` (`F_seed_stability`) | 23 | post hoc |
| S-Table | Paired Model 4 vs Model 1 | `results/19_model4_checks/model4_checks.json` (`C_paired_model4_vs_model1`) | 19 | post hoc |
| S-Table | Model 4 genes (ranked) and biology | `results/19_model4_checks/model4_genes_ranked.csv`, `model4_checks.json` (`D_gene_biology`) | 19 | post hoc |
| S-Table | Clinical/genomic benchmark | `results/10_clinical_genomic_benchmark/` | 10 | post hoc |
| S-Table | Model 3 (all genes) for comparison | `results/11_multicohort_loco/`, `results/13_robustness/`, `results/16_bootstrap_added_value/`, `results/17_heldout_calibration_tdauc/` | 11–17 | post hoc |
| S-Table | Microarray-only LOCO | `results/11_multicohort_loco_microarray_only/` | 11 | post hoc |
| S-Results | WP1 random-signature null | `results/03_random_signature_null/` | 03 | registered |
| S-Results | WP4 calibration, td-AUC (Model 1) | `results/04_calibration_tdauc/` | 04 | registered |
| S-Results | WP2b CLL-map validation (Models 1–2) | `results/05_cllmap_external_validation/` | 05 | registered |
| S-Results | WP3 IGHV dependence | `results/06_ighv_dependence/ighv_dependence.json` | 06 | registered (GSE9992 deviation noted) |
| S-Results | WP5 fully nested ranking | `results/07_nested_ranking/` | 07 | registered |
| S-Results | WP2a U133A/B validation | `results/08_u133ab_external_validation/` | 08 | registered |
| S-Methods | Input provenance (raw GEO rebuild) | `results/00b_rebuild_microarray_inputs/`, `config/data_manifest.tsv` | 00, 00b | — |

## Rules for writing
- Pitch, title, abstract draft, Results order and reviewer answers: see `FRAMING.md`.
- Lead with the cohort-level held-out C values, then the pooled estimate with I² and the prediction interval. Say that bootstrap intervals condition on the fitted scores.
- Keep the three evaluations of Model 4 apart in the abstract and Fig 1: nested procedure (0.642–0.792), locked specification refit (optimistic: configuration chosen with all cohorts), final locked weights (31 same-study patients, C 0.645, 0.488–0.802). State that Model 4 was developed post hoc, that the OSF registrations cover Models 1–2 only, and that the Model 4 addenda are drafts.
- Added value over the strongest comparators comes from step 24 (fully nested). Say that the nested score is trained partly on same-cohort patients and that a transported score adds about +0.01 beyond IGHV + clusters (exploratory). Never present the step 22 A(2) or step 23 F ΔC as confirmatory.
- Label the +0.049 result as "a separate 200-gene score vs IGHV + genomics + age + sex", never as Model 4.
- GSE22762: state that its time origin and pre-treatment status are not stated by the source, give the step 25 internal checks, and give the results without GSE22762. Qualify the U133A/B test as same-study and dependent on GSE22762-trained information.
- Say "IGHV + genomics" results apply to ranking; no absolute treatment probabilities. Name IPS-E as the missing benchmark for early, asymptomatic CLL.
- Report the mutated-IGHV result as exploratory and always next to the unmutated-IGHV result.
- The README's development cohorts are one microarray platform (U133 Plus 2.0, two cohorts) and RNA-seq (two cohorts); U133A/B is the separate test platform.
- Do not claim the score is better than, or adds clear discrimination beyond, the CLL-map expression clusters (step 22 A): say it is statistically independent of them but largely recaptures their information.
- Quote held-out numbers for Models 3–4, never the locked model scored on its own training cohorts. Call the nested numbers the *procedure* estimate and the step 19 E numbers the *locked specification*; never call nested numbers "the locked Model 4".
- Say "composition-filtered", never "composition-free". Say "IGHV + 12 genomic lesions/mutations + age + sex" for the full panel.
- Disclose that the main gene filter used all four cohorts' expression (transductive, outcome-free) and give the step 21 training-only result.
- The section 2 added-value numbers (step 12/16) are from a 200-gene score fitted inside CLL-map, not Model 4; say so.
- State that random 1,000-gene sets come close (step 19 F): claim a multicohort expression score, not a gene signature.
- Label every post hoc result as post hoc; state that Model 4 was chosen after step 15.
- C-index: steps 01–04, 07, 08 use lifelines; others use scikit-survival (differences in the 4th decimal only).
- Model 1 in GSE22762 has two valid values: C 0.720 with its development scaler (the original June 2026 rule; step 01 reproduces it exactly; Fig 1, with the 5,000-bootstrap CI from the September 2026 revision) and C 0.722 with within-cohort z-scoring (steps 18–19, so all signatures are scored the same way). Say which rule each number uses.
