# Model card — Model 4 (main CLL-TTFT score)

Format follows Mitchell et al., "Model Cards for Model Reporting" (FAT* 2019), adapted for a prognostic research model. Reporting follows TRIPOD+AI where applicable. Model 3 (all genes) is the main comparator; its numbers are in the README and `results/`.

## Model details
- **Type:** linear risk score; ridge-penalised Cox proportional hazards model with a baseline hazard stratified by cohort.
- **Inputs:** expression of 1,000 genes (log2 microarray intensity or log2(TPM + 1)), z-scored within the cohort being scored. Genes tied to non-tumour cell content were excluded before modelling.
- **Output:** continuous risk score (higher = shorter time to first treatment). No absolute-risk prediction.
- **Version:** locked Dec 4, 2026 (`models/model4_locked/`, SHA-256 in `SHA256SUMS`). Developer: Aarav Mehta. License: MIT.

## Intended use
- Research on prognostic expression programs in untreated CLL, and comparison with IGHV and genomic markers.
- **Not** for clinical decisions. Not validated prospectively, in a regulated assay, or for single-patient scoring.

## Training data
GSE39671 (130 patients, 67 events; blood samples with >90% CLL cells; U133 Plus 2), GSE22762 GPL570 subset (70 / 35; PBMC), CLL-map ICGC (240 / 131; RNA-seq) and CLL-map DFCI (95 / 47; RNA-seq). Endpoint: time from sample to first treatment. All untreated at sampling. 10,290 genes after removing 378 composition-linked genes.

## Evaluation (patients scored by models that never saw their outcomes)
- **Held-out C, Model 4 procedure** (nested leave-one-cohort-out; configuration chosen without the held-out cohort, so not always Model 4's own): 0.768 (GSE22762), 0.713 (ICGC), 0.792 (DFCI), 0.642 (GSE39671).
- **Held-out C, locked specification** (Model 4's configuration refit without each cohort; slightly optimistic because the configuration was chosen with all four): 0.802, 0.726, 0.790, 0.642.
- **Random-gene null** (step 19): random 1,000-gene sets fitted the same way reach mean C 0.743 / 0.730 / 0.774 / 0.625; the locked specification sits at the 99th / 39th / 86th / 91st percentile. The signal is a broad expression program, not a specific gene list.
- **CLL-map (held-out procedure scores):** HR 1.73 per SD (1.39–2.16) adjusted for IGHV, TP53, ATM, trisomy 12, del13q, NOTCH1, SF3B1, age and sex; 1.61 (1.27–2.04) when cell-composition scores are added as well. td-AUC 0.81 (2 y), 0.84 (5 y).
- **Added value (bootstrap 95% CI):** a 200-gene composition-filtered expression score fitted by cross-validation inside CLL-map adds +0.049 C over IGHV + 12 genomic lesions/mutations + age + sex (+0.022 to +0.081). In a Cox model the score and the genomic panel each add to the other (likelihood-ratio p ≈ 1 × 10⁻⁶ and 3 × 10⁻⁶).
- **Subgroups:** mutated IGHV C 0.674 (n 217); unmutated IGHV C 0.551 (n 116).
- **IGHV:** largely tracks IGHV status (AUC 0.92–0.95 in three independent GEO cohorts), yet adds beyond IGHV in CLL-map (HR 1.84 per SD).
- **Fully untouched test** (31 GSE22762 U133A/B patients, 21 events, same study as GSE22762): C 0.645 (0.488–0.802). Not better than Model 1 (0.686); too small to be conclusive.
- **Robustness** (step 19): held-out C is stable across composition cut-offs (mean 0.722 / 0.729 / 0.736 at |r| 0.3 / 0.4 / 0.5); no proportional-hazards departure in CLL-map (p 0.82 adjusted); better than Model 1 on the same patients in CLL-map (pooled +0.106, +0.062 to +0.158).
- **Training-only composition filter** (step 21): choosing the composition-linked genes from the training cohorts only gives the same held-out accuracy (mean C 0.736 procedure, 0.739 locked specification).
- **Beyond published expression clusters** (step 22): independent of IGHV + CLL-map expression clusters (HR 1.44 per SD) but adds little discrimination beyond them (ΔC +0.010, CI includes 0).
- **Competing risk** (step 22): Fine-Gray subdistribution HR 1.67 adjusted for IGHV + genomics; conclusions unchanged.
- **Single-patient scoring** (step 21): standardising each patient with a fixed same-platform reference cohort keeps C (DFCI 0.792, ICGC 0.722, GSE22762 0.801, GSE39671 0.649), but absolute levels shift when the reference differs in sample type.
- **Partial CLL-IPI** (TP53, IGHV, age; stage and β2-microglobulin unavailable): C 0.658 vs 0.734 for the score; score HR 2.13 per SD after adjustment (p 5 × 10⁻¹⁹). Not compared with the complete CLL-IPI or IPS-E.
- **Calibration slope** (held-out): 1.95 / 1.36 / 1.46 (GSE22762 / ICGC / DFCI; predictions too cautious) and 0.32 (GSE39671; too extreme).

## Known limitations and risks
- Developed after the outcomes of all cohorts were known (post hoc), and chosen as the main model after the composition analysis. Needs an untouched external cohort.
- Needs a batch of samples for within-cohort standardisation, and is sensitive to case mix in that batch.
- The main analysis chose composition-linked genes from the expression of all four cohorts (transductive; outcome-free). A training-only filter gives the same results (step 21).
- Composition-linked genes were removed by a correlation threshold (|r| ≥ 0.4); weaker composition effects may remain (results are stable at 0.3 and 0.5).
- Random gene sets come close to the model, so individual gene weights should not be interpreted biologically.
- Confidence intervals leave out model-selection and fitting uncertainty.
- Much of the score is an IGHV-linked expression program (41 of the top 50 genes differ by IGHV status).
- 1,000 genes: a research model, not a compact clinical assay.
- Time runs from sampling in every cohort (for GSE22762, GEO does not state the origin of "time to treatment"; taken as sampling). Cohorts differ in centre, treatment era and follow-up. Absolute-risk calibration is not established.
- A single IGHV-associated gene (LPL) reaches C 0.63–0.78; Model 4 is better pooled (+0.038, 0.011–0.069) but not clearly within each cohort (step 23).
- Ethnicity and ancestry were not recorded in the source data, so performance across populations is unknown.

## Ethical considerations
De-identified public data. No new patient data were collected.
