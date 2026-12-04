# Model card — Model 3 (CLL-TTFT multicohort expression score)

Format follows Mitchell et al., "Model Cards for Model Reporting" (FAT* 2019), adapted for a prognostic research model. Reporting follows TRIPOD+AI where applicable.

## Model details
- **Type:** linear risk score; ridge-penalised Cox proportional hazards model with a baseline hazard stratified by cohort.
- **Inputs:** expression of 200 genes (log2 microarray intensity or log2(TPM + 1)), z-scored within the cohort being scored.
- **Output:** continuous risk score (higher = shorter time to first treatment). No absolute-risk prediction.
- **Version:** locked Dec 4, 2026 (`models/model3_locked/`, SHA-256 in `SHA256SUMS`). Developer: Aarav Mehta. License: MIT.

## Intended use
- Research on prognostic expression programs in untreated CLL, and comparison with IGHV and genomic markers.
- **Not** for clinical decisions. Not validated prospectively, in a regulated assay, or for single-patient scoring.

## Training data
GSE39671 (130 patients, 67 events; purified CLL cells; U133 Plus 2), GSE22762 GPL570 subset (70 / 35; PBMC), CLL-map ICGC (240 / 131; RNA-seq) and CLL-map DFCI (95 / 47; RNA-seq). Endpoint: time from sample to first treatment. Untreated at sampling. 10,668 genes shared across platforms.

## Evaluation
- **Nested leave-one-cohort-out** (configuration chosen without the held-out cohort): C = 0.805 (GSE22762), 0.699 (ICGC), 0.781 (DFCI), 0.652 (GSE39671).
- **CLL-map, held-out score:** HR 1.49 per SD (1.21–1.82) adjusted for IGHV, TP53, ATM, trisomy 12, del13q, NOTCH1, SF3B1, age and sex. td-AUC 0.78 (2 y), 0.82 (5 y).
- **Subgroups:** mutated IGHV C 0.644 (n 217); unmutated IGHV C 0.547 (n 116).
- Apparent (training) C values in the meta file are **not** validation results.

## Known limitations and risks
- Developed after outcomes of all cohorts were known (post hoc). Needs an untouched external cohort.
- Needs a batch of samples for within-cohort standardisation, and is sensitive to case mix in that batch.
- Cell composition (platelet, myeloid, T/NK content, likely reflecting leukemic fraction) is a major component of the score. The tumour-intrinsic part survives adjustment in 3 of 4 cohorts (step 15).
- Held-out calibration slope is near 1 in three cohorts but 0.32 in GSE39671 (over-dispersed predictions).
- Cohorts differ in time origin, centre, treatment era and follow-up. Calibration in absolute risk is not established.
- Ethnicity and ancestry were not recorded in the source data, so performance across populations is unknown.

## Ethical considerations
De-identified public data. No new patient data were collected.
