# Model card — Model 4 (CLL-TTFT main score)

Format after Mitchell et al., "Model Cards for Model Reporting" (FAT* 2019), adapted for a prognostic research model; reporting follows TRIPOD+AI where applicable.

## Model details
- **Type:** linear risk score from a ridge-penalised Cox model (penalty 1, lifelines scale) with baseline hazards stratified by cohort.
- **Inputs:** expression of 1,000 genes (log2 microarray intensity or log2(TPM + 1)), z-scored within the cohort being scored. Genes are the top 1,000 by stratified univariate Cox score among 10,290 composition-filtered genes.
- **Output:** continuous score; higher = shorter time to treatment. No absolute risk.
- **Version:** locked Dec 4, 2026 (`models/model4_locked/`, SHA-256 in `SHA256SUMS`). Developer: Aarav Mehta. License: MIT.
- **Registration:** developed post hoc, after the outcomes of all training cohorts were known. The OSF registrations (u5fsh, vepmd) cover Models 1–2 only.

## Intended use
- Research on prognostic expression programs in CLL and their overlap with IGHV status, genomic lesions and expression subtypes.
- **Not** for clinical decisions. Not validated prospectively, as a regulated assay, or for single-patient scoring.

## Training data
GSE39671 (130 patients, 67 events; U133 Plus 2.0; blood CLL cells), GSE22762 GPL570 (70 / 35; U133 Plus 2.0; PBMC), CLL-map ICGC (240 / 131; RNA-seq) and CLL-map DFCI (95 / 47; RNA-seq). Endpoint: time to treatment from sample collection. In GSE22762, 7 of 70 patients (status unknown for 6) were treated before sampling; for them the event is the next treatment.

## Evaluation

All held-out estimates come from patients whose outcomes did not enter the model that scored them. Bootstrap intervals hold fitted scores fixed and omit model-selection uncertainty.

| Evaluation | Result |
|---|---|
| Nested leave-one-cohort-out (primary) | C 0.642 (GSE39671), 0.768 (GSE22762), 0.713 (ICGC), 0.792 (DFCI); pooled 0.729 (0.668–0.789), I² 76%, prediction interval 0.46–0.99 |
| Locked specification refit (optimistic) | 0.642, 0.802, 0.726, 0.790 |
| Final locked weights, 31 GSE22762 U133A/B patients (same study) | C 0.645 (0.488–0.802); Models 1 and 2: 0.686 and 0.715; 0.590 with no GSE22762 outcomes in training |
| GSE22762 untreated at sampling (scores trained without GSE22762 outcomes) | C 0.788 (n 77) |
| Without GSE22762 | C 0.610 / 0.723 / 0.786; CLL-map HR 1.82 per SD |
| CLL-map, adjusted Cox (n 333) | HR 1.73 per SD (1.39–2.16) after IGHV, genomic lesions, age and sex; 1.44 after IGHV + expression clusters; 1.20 (0.87–1.66) after all public markers |
| CLL-map, added discrimination of a transported score | ΔC −0.004 (−0.008 to −0.001) over IGHV + expression clusters; no meaningful gain over IGHV or IGHV + genomics |
| IGHV | AUC 0.92–0.95 for IGHV status in three further GEO cohorts; C 0.674 within IGHV-mutated, 0.551 within unmutated CLL (exploratory) |
| Specificity | Random 1,000-gene sets: Model 4 at the 39th–99th percentile; LPL alone C 0.63–0.78 |
| Calibration slope (held-out) | 0.32 (GSE39671) to 1.95 (GSE22762); the score ranks patients and gives no absolute treatment probability |

Source files for every number: [`PAPER_MAP.md`](PAPER_MAP.md).

## Limitations
- Post hoc development; the only test of the final weights is small and from the same study as a training cohort.
- Largely an IGHV-linked expression program; random gene sets perform about as well, so individual gene weights should not be interpreted.
- Needs a batch of samples for within-cohort standardisation; against a fixed same-platform reference the mean score shifted by up to 2.76 SD between the two microarray cohorts.
- Cross-platform transfer is limited: trained on microarrays alone it reaches C 0.589 in CLL-map RNA-seq.
- The composition filter and shared gene list used expression (not outcomes) from all cohorts, including held-out ones; a training-only filter gives the same accuracy.
- The full CLL-IPI and IPS-E could not be computed from public data.
- Ancestry was not recorded in the source data, so performance across populations is unknown.

## Ethical considerations
De-identified public data. GSE22762 treatment status at sampling was provided in de-identified form by the original study investigators and is not redistributed; only aggregate results are reported.
