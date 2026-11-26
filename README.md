# CLL Transcriptomic Survival Model

Development and external validation of a 30-gene transcriptomic Cox model for time to treatment in chronic lymphocytic leukemia (CLL).

## September 24, 2026 scientific revision

Notebook 12 and the accompanying core metrics JSON supersede the methodological terminology and interpretation in the original June 2026 repository documentation. The original scripts (00–11) remain unchanged for historical reproducibility. This revision documents the existing research; no new model training or validation was performed as part of the repository synchronization.

## Cohorts and endpoint

| Cohort | Samples | Treatment events | Censored |
| --- | ---: | ---: | ---: |
| GSE39671 (development) | 130 | 67 | 63 |
| GSE22762 (external validation) | 70 | 35 | 35 |

The endpoint is source-defined time to treatment (TTT). GSE39671 measures time from sampling to first treatment; GSE22762 uses its source-provided treatment interval. The time origin is not uniformly diagnosis across cohorts. Both analyzed cohorts use GPL570 microarray data.

## Model and evaluation

- Five outer folds and three inner folds for nested development evaluation.
- Bootstrap-based feature stability ranking over 150 development-cohort resamples; this is not classical sparse stability selection.
- Fixed 30-gene compact signature; final model is L2-regularized (Ridge) Cox proportional hazards regression, with penalizer 1.0 and l1_ratio 0.0.
- External scoring uses development-derived standardization and the locked development median threshold, without coefficient refitting or threshold adjustment in the primary validation.
- The fixed-panel internal evaluation is post-selection because feature ranking used the full development cohort.

## Results (September revision)

| Metric | Value |
| --- | --- |
| Whole-development nested CV C-index (mean ± SD) | 0.6615 ± 0.0395 |
| Fixed-panel post-selection CV C-index (mean ± SD) | 0.6876 ± 0.0666 |
| Apparent development C-index | 0.7363 |
| External C-index (95% CI; 5,000 bootstrap resamples) | 0.7198 (0.6197–0.8142) |
| External continuous risk HR per external-cohort SD (95% CI) | 2.33 (1.62–3.34) |
| External high vs low risk HR (95% CI) | 3.95 (1.63–9.57) |
| External log-rank p-value | 0.001043 |
| PH test p-values (continuous / binary) | 0.298 / 0.405 |
| 28-gene sensitivity C-index (excluding EIF1AY and KDM5D) | 0.7276 |

The paired C-index difference (28 minus 30 genes) is 0.0078 (95% CI −0.0178 to 0.0337); the 28-gene model is a sensitivity analysis, not a demonstrated improvement. The directional pathway analysis is exploratory (FDR < 0.10). Coefficient directions and enrichment do not establish causal effects or pathway activation.

## Pipeline

- 00 Setup
- 01 Download and audit
- 02 Process expression
- 03 Model training and evaluation
- 04 External validation
- 05 Bootstrap feature ranking (historical filename: stability selection)
- 06 Compact model retraining
- 07 Compact external validation
- 08 Benchmark models
- 09 Time-dependent AUC and calibration (historical analysis; AUC excludes early-censored observations and is not IPCW-adjusted)
- 10 Biological interpretation
- 11 Original publication figures and tables
- [12 Methods audit and sensitivity](12_METHODS_AUDIT_AND_SENSITIVITY.ipynb) — September revision, original saved notebook and outputs
- [September core metrics](FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json) — authoritative reported numerical results

## Limitations and reproducibility

Retrospective modest-sized cohorts, nonuniform endpoint origins, differing sample composition and limited harmonized clinical covariates constrain interpretation. Clinical incremental value, clinical utility and prospective performance are not established. The notebook uses Google Colab/Drive paths and requires the original datasets and intermediate artifacts; a clean end-to-end rerun has not been verified during this synchronization. The earlier conference abstract reflects a prior analysis description, while the core external findings remain unchanged.
