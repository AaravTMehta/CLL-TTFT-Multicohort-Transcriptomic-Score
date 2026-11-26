# HOSA CLL Phase 7 — Master figure manifest

Generated 2026-11-26. Scientific freeze preserved: no model was fitted, tuned or re-optimised for any figure. Every plotted number is either (i) recomputed from archived patient-level inputs and asserted equal to the frozen value, or (ii) read from an archived Phase 4 JSON and asserted equal to the frozen value (`scripts/data.py`, `FREEZE`). The September 30-gene model files are read only.

Status key (no panels pending): **Verified-R** recomputed from patient-level data and matched to the freeze; **Verified-A** read from archived results and matched to the freeze; **Conceptual** schematic/illustrative, no data. No panel is pending.

## Source files

| ID | File | Location | SHA-256 (first 16) | Patient-level |
|---|---|---|---|---|
| S1 | `gse22762_X_gene_aligned.tsv.gz` | Drive `CLL_TTFT_PROJECT/data/processed` | 621511260c52f28c | yes (private) |
| S2 | `gse22762_survival_aligned.csv` | Drive `data/interim` | aa41472d5bab080a | yes (private) |
| S3 | `compact_gse22762_external_predictions_locked.csv` | Drive `results/tables` | 1c63666a4453b091 | yes (private) |
| S4 | `compact_cox_elastic_net_coefficients_gse39671.csv` | Drive `results/tables` | 225607c64628ecaf | no |
| S5 | `compact_cox_elastic_net_scaler_gse39671.joblib` + `_feature_list_` | Drive `results/model_artifacts` | dfd353e3a1ef3c8c | no |
| S6 | `compact_gse22762_external_validation_metrics_locked.json` | Drive `results/tables` | fc598b9b3b627293 | no |
| S7 | `participants.5m5qqp.tsv` (CLL-map) | Drive Phase 4 data folder | 39e21ae55c36cbd4 | yes (private) |
| S8 | `FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json` | GitHub (repo root) | — | no |
| S9 | `phase4/E04_results.json` | GitHub | — | no |
| S10 | `phase4/E05_results.json`, `E05_model_artifacts.json` | GitHub | — | no |
| S11 | `phase4/E06_results.json`, `E06_calibration_uncertainty.json` | GitHub | — | no |
| S12 | `phase4/E07_results.json`, `phase4/verification.json` | GitHub | — | no |
| S13 | `E05_heldout_predictions.csv` (recovered; identical copy inside `CLL_HOSA_Phase4_Results.zip`) | private archive (supplied by the student researchers, 2026-11-26) | 7691755d1d4d7ba3 | yes (private) |
| — | `cllmap_rnaseq_tpms_full.tsv.gz` (78.8 MB) | Drive (not needed: S13 verified) | b88c32730ca82a06 | yes |

All 13 archived scripts and JSON files in the recovered zip are byte-identical to `phase4/` in the repository. S13 verification: `scripts/verify_recovered_predictions.py` → `quality_control/recovered_predictions_verification.json` (PASS).

Hashes for S1, S2 and S7 match `phase4/input_manifest.json`.

## Panels

| Panel | Scientific purpose | Source | Transformations / procedure | Uncertainty shown | Status |
|---|---|---|---|---|---|
| 1a | Framework; separates Study A and B | Protocol, freeze, README | Schematic (editable vector) | — | Conceptual (facts checked against freeze) |
| 1b | Cohort sizes, events, censoring | S8 (Study A); S7 re-filtered with locked `run.py` eligibility rules (Study B) | Counts; NHLBI hatched as descriptive | — | Verified-R (B) / Verified-A (A) |
| 1c | Fully nested CV architecture | S9, `run.py e04` | Schematic with E04 mean ± SD | fold SD | Verified-A |
| 2a | Measured expression of 30 genes, external cohort | S1, S3, S5 | Development-scaler z-scores reproduce locked scores (max abs diff < 1e-15); display rows re-standardised within GSE22762, clipped ±2.5; columns ordered by locked score | — | Verified-R |
| 2b | Signed frozen coefficients | S4 (signs checked vs S8) | Sorted by coefficient | — | Verified-A |
| 2c | External KM by locked group (dominant) | S1–S6 | lifelines KM, log–log Greenwood 95% CI, Cox HR, log-rank; risk table at 0–5 y | 95% CI bands, HR CI | Verified-R (C 0.719791, HR 3.9491 [1.6296–9.5699], P 0.00104315, 42/28) |
| 2d | Nested folds vs external C | S9, S8 | Fold values, mean, sample SD; external bootstrap CI | fold SD vs bootstrap CI (labelled separately) | Verified-A |
| 3a | C-index of 3 models | S10 | — | 95% bootstrap CI (5,000) | Verified-A; clinical-only C recomputed from S7 (0.705911) |
| 3b | Paired C-index differences | S10 | — | paired 95% CI | Verified-A |
| 3c | KM, combined model, DFCI | S13, S10 (threshold), S12 | Locked ICGC median threshold (−0.000955); lifelines KM, log–log Greenwood 95% CI, Cox HR, log-rank; risk table every 2 y | 95% CI bands, HR CI | Verified-R (52/46; HR 4.9972 [2.3862–10.4655]; P 2.4868 × 10⁻⁶; C-indices match freeze) |
| 4a | 1-/3-year IPCW AUC | S11 | — | none archived (stated) | Verified-A |
| 4b | Brier, integrated Brier | S11 | — | none archived (stated) | Verified-A |
| 4c | 3-year calibration, combined | S11 (`calibration_groups`, Greenwood CIs) | Tertiles from ICGC thresholds; KM observed | Greenwood log–log 95% CI | Verified-A (group n and observed matched across both files) |
| 4d | Sensitivity analyses | S10, S12 | — | CI for primary; paired Δ CIs where archived | Verified-A |
| 5a–c | Clinical problem, workflow, adaptation | — | Conceptual vector drawing | — | Conceptual (explicitly labelled) |
| P1–P5 | HOSA poster versions | same as above | Simplified redraws at print size, ≥ 24 pt | as above | Verified (same sources) |
| P6 | Optional Study B KM poster figure | S13 | as 3c, at print size | as 3c | Verified-R |

## Outputs

- `figures/publication/` — Figure1–5 as PDF (TrueType-embedded, editable), SVG (live text), PNG (600 dpi), 183 mm wide.
- `figures/individual_panels/` — every panel as PDF/SVG/PNG.
- `figures/poster/` — simplified HOSA set (P3 and P4 are two-plot composites), 300 dpi at print size.
- `figures/poster_strict/` — conservative fallback: five single-element images.
- `source_data/aggregate/` — repository-safe aggregate values behind each data panel.
- `source_data/private/` — patient-level display data (Fig. 2a, 2c, 3c); **excluded from Git**.
- `captions/CAPTIONS.md` — publication and HOSA captions.
- `quality_control/` — `qc_report.json` (automated checks), `QC_REPORT.md`.
