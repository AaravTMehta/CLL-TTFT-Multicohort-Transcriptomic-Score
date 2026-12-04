# Legacy pipeline (June–September 2026)

The original development and external validation of the 30-gene model (Model 1), as used for the AJH 2026 abstract (PO26) and the September 24, 2026 methods revision. **Kept unchanged for the historical record**: only the file names lost a " (1)" suffix when they moved here on Dec 4, 2026. These scripts originally ran in Google Colab with Google Drive paths, so they will not run as-is from this folder.

| Script | Role |
|---|---|
| 00–02 | setup, GEO download and audit, probe → gene processing (produce the `*_aligned` input files) |
| 03–04 | model training and first external validation |
| 05–07 | bootstrap feature ranking (historical name "stability selection"), compact 30-gene retrain, locked external validation |
| 08–11 | benchmarks, td-AUC/calibration, pathway interpretation, publication figures |
| 12 (notebook) + `FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json` | September 2026 methods audit; these supersede the terminology of 00–11 |

The locked outputs of this pipeline are in `models/model1_locked/`. Their reproduction is checked by `pipeline/01_reproduce_model1.py`.

Key September 2026 numbers: whole-development nested CV C 0.6615 ± 0.0395; fixed-panel post-selection CV C 0.6876 ± 0.0666 (optimistic, because selection used the full cohort); external C (GSE22762, n 70) 0.7198 (0.6197–0.8142); high vs low HR 3.95 (1.63–9.57).
