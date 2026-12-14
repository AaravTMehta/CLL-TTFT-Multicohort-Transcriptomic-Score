# Paper → results map

Where every number, table and figure in the manuscript comes from. All files are produced by `make all` (step 27 by `make private`) and checked by `make check`. Step numbers match the "Source: step …" notes in the Supplementary Material.

"Post hoc" = developed after the outcomes of all four training cohorts were known. The OSF registrations ([u5fsh](https://osf.io/u5fsh), [vepmd](https://osf.io/vepmd)) cover Models 1–2 only; see [`prereg/README.md`](../prereg/README.md).

## Main text

| Item | Content | Result file (key) | Step |
|---|---|---|---|
| Table 1 | Cohorts: n, events, median time to treatment, follow-up, age, sex, IGHV, time origin | `results/09_cohort_characteristics/table1_cohorts.csv` | 09 |
| Table 1 note | GEO cohorts: sex inferred from expression (RPS4Y1 above XIST) | `results/23_technical_qc/technical_qc.json` (`C_sex_qc.geo_inferred_sex`) | 23 |
| Table 1 note | GSE22762 patients treated before sampling (7 of 70 GPL570, 6 unknown; 11 of 31 U133A/B) | `results/27_gse22762_treatment_status/gse22762_treatment_status.json` (`GPL570.counts`, `U133AB.counts`) | 27 |
| Figure 1 | Held-out C per cohort: Model 4 locked specification, Model 4 and Model 3 procedures, Model 1 | `docs/figures/fig1_heldout_discrimination.png`; values in `results/30_manuscript_figures/figures.json` | 30 |
| Text | Model 4 nested held-out C and CIs | `results/11_multicohort_loco_composition_free/multicohort_loco.json` (`nested_loco`) | 11 |
| Text | Pooled C, I², prediction interval (DerSimonian–Laird) | `results/22_marker_adjustment/marker_adjustment.json` (`D_random_effects`) | 22 |
| Text | REML pooling (sensitivity) | `results/29_cllmap_subgroups/cllmap_subgroups.json` (`D_reml_pooled_C`) | 29 |
| Text | Training-only composition filter | `results/21_model4_sensitivity/model4_sensitivity.json` (`A_training_only_composition_filter`) | 21 |
| Figure 2 | Kaplan–Meier by held-out score tertile, each cohort, log-rank P | `docs/figures/fig2_km_heldout_by_cohort.png`; `results/28_figure2_km/figure2_km.json` | 28 (from 17) |
| Text | Model 4 vs Model 1, paired | `results/19_model4_checks/model4_checks.json` (`C_paired_model4_vs_model1`) | 19 |
| Text | U133A/B test set: Models 1, 2, 4 | `results/08_u133ab_external_validation/u133ab_external_validation.json` (`models`) | 08 |
| Text | U133A/B with no GSE22762 outcomes in training (0.590) | `results/25_gse22762_time_origin/gse22762_time_origin.json` (`F_u133ab_no_gse22762_outcomes`) | 25 |
| Text | Random 1,000-gene null | `results/19_model4_checks/model4_checks.json` (`F_random_gene_null`) | 19 |
| Text | IGHV AUC in GSE28654, GSE51529, GSE9992 | `results/06_ighv_dependence/ighv_dependence.json` (`WP3a`) | 06 |
| Text | Top-50 genes differing by IGHV | `results/19_model4_checks/model4_checks.json` (`D_gene_biology`) | 19 |
| Text | LPL vs Model 4 | `results/23_technical_qc/technical_qc.json` (`A_single_genes`) | 23 |
| Text | HR after IGHV + clusters; + genomics; epitype/epiCMIT; all public markers | `results/22_marker_adjustment/marker_adjustment.json` (`A_expression_clusters`, `B_epigenetics`) | 22 |
| Text | HR 1.73 after IGHV + genomics + age + sex | `results/13_robustness_composition_free/robustness.json` (`cox_multivariable`) | 13 |
| Text | HR 1.65 in the same 291 patients; missing-data overlap | `results/29_cllmap_subgroups/cllmap_subgroups.json` (`B_attenuation`, `A_missing`) | 29 |
| Text | Competing risk (Fine–Gray) | `results/22_marker_adjustment/marker_adjustment.json` (`C_competing_risk`) | 22 |
| Text | Proportional hazards | `results/19_model4_checks/model4_checks.json` (`B_proportional_hazards`) | 19 |
| Table 2 | Transported score (trained on GSE39671 + GSE22762) over four comparators | `results/24_nested_added_value/nested_added_value.json` (`C_mean_over_repeats`, `differences`: `*_XA-*`) | 24 |
| Figure 3 | Kaplan–Meier by tertile in IGHV-mutated CLL | `docs/figures/fig3_km_mcll.png`; `results/30_manuscript_figures/figures.json` | 30 (from 13) |
| Text | Within-IGHV C, CIs, interaction model HRs and P | `results/29_cllmap_subgroups/cllmap_subgroups.json` (`C_ighv_subgroups`) | 29 |
| Text | Results without GSE22762 | `results/25_gse22762_time_origin/gse22762_time_origin.json` (`B_…`, `D_…`, `E_…`) | 25 |
| Text | GSE22762 untreated at sampling (C 0.788, n 77) | `results/27_gse22762_treatment_status/gse22762_treatment_status.json` (`pooled_both_platforms`) | 27 |
| Discussion | Partial CLL-IPI | `results/21_model4_sensitivity/model4_sensitivity.json` (`C_partial_CLL_IPI`) | 21 |
| Discussion | Microarray-only score in CLL-map (C 0.589) | `results/24_nested_added_value/nested_added_value.json` (`C_mean_over_repeats.XA`) | 24 |
| Discussion | Single-patient scoring against a fixed reference (2.76 SD shift) | `results/21_model4_sensitivity/model4_sensitivity.json` (`B_single_patient_fixed_reference`) | 21 |

## Supplementary Material

| Item | Content | Result file (key) | Step |
|---|---|---|---|
| Supplementary Methods | Input provenance and hashes | `config/data_manifest.tsv`, `results/00b_rebuild_microarray_inputs/` | 00, 00b |
| Table S1 | Within-CLL-map score over four comparators (optimistic; not used for inference) | `results/24_nested_added_value/nested_added_value.json` (`differences`: `*_X-*`) | 24 |
| Table S2 | The 16 configurations and their plain LOCO C | `results/11_multicohort_loco*/multicohort_loco.json`, `results/14_lock_multicohort_model*/` | 11, 14 |
| Table S3 A | Without GSE22762 in training or testing | `results/25_gse22762_time_origin/gse22762_time_origin.json` | 25 |
| Table S3 B | Within GSE22762 by treatment status at sampling | `results/27_gse22762_treatment_status/gse22762_treatment_status.json` | 27 |
| Table S4 | Death before treatment as a competing event | `results/22_marker_adjustment/marker_adjustment.json` (`C_competing_risk`) | 22 |
| Table S5 A | Single-gene comparators, Uno's C | `results/23_technical_qc/technical_qc.json` (`A_single_genes`, `B_censoring_robust_C`) | 23 |
| Table S5 B | Further adjustment, sex QC, partial CLL-IPI, proportional hazards | steps 13, 19 B, 21 C, 22 B, 23 C, 29 B (files above) | — |
| Table S5 C | IGHV subgroups | `results/29_cllmap_subgroups/cllmap_subgroups.json` (`C_ighv_subgroups`) | 29 |

## Reporting conventions

- *Procedure* (nested) estimates: the configuration is chosen and fitted without the held-out cohort; this is the primary result. *Locked specification* estimates refit Model 4's configuration without the held-out cohort and are optimistic.
- Bootstrap intervals hold fitted scores fixed and omit model-selection uncertainty.
- Harrell's C: steps 01–04, 07 and 08 use lifelines; the other steps use scikit-survival. They differ only in how pairs tied on time are counted (fourth decimal).
- Model 1 in GSE22762 is C 0.720 with its development scaler (Figure 1; step 01) and 0.722 with within-cohort scaling (step 18).
- "Composition-filtered" is the method name; the identifier `composition_free` in folder names and locked-model metadata is historical and kept because the locked files are hashed.
