# Model card — Model 4 (main CLL-TTFT score)

Format follows Mitchell et al., "Model Cards for Model Reporting" (FAT* 2019), adapted for a prognostic research model. Reporting follows TRIPOD+AI where applicable. Model 3 (all genes) is the main comparator; its numbers are in the README and `results/`.

## Model details
- **Type:** linear risk score; ridge-penalised Cox proportional hazards model with a baseline hazard stratified by cohort.
- **Inputs:** expression of 1,000 genes (log2 microarray intensity or log2(TPM + 1)), z-scored within the cohort being scored. Genes tied to non-tumour cell content were excluded before modelling.
- **Output:** continuous risk score (higher = shorter time to first treatment). No absolute-risk prediction.
- **Version:** locked Dec 4, 2026 (`models/model4_locked/`, SHA-256 in `SHA256SUMS`). Developer: Aarav Mehta. License: MIT.
- **Registration status:** developed post hoc. The OSF registrations (u5fsh, vepmd) cover Models 1–2 only. The Model 4 validation plans (`prereg/ADDENDUM3_DRAFT.md`, `prereg/ADDENDUM4_GSE123075_PLAN.md`) are not registered.

## Intended use
- Research on prognostic expression programs in untreated CLL, and comparison with IGHV and genomic markers.
- **Not** for clinical decisions. Not validated prospectively, in a regulated assay, or for single-patient scoring.

## Training data
GSE39671 (130 patients, 67 events; blood samples with >90% CLL cells; U133 Plus 2), GSE22762 GPL570 subset (70 / 35; PBMC; U133 Plus 2), CLL-map ICGC (240 / 131; RNA-seq) and CLL-map DFCI (95 / 47; RNA-seq): one microarray platform and RNA-seq. Endpoint: time from sample to first treatment. GSE39671 and CLL-map: untreated at sampling and time from sampling, as stated by the sources. GSE22762: neither the time origin nor treatment status at sampling is stated by the source (its array cohort was 83% treatment-naive, 17% pretreated per a later paper); time from sampling is assumed (step 25). 10,290 genes after removing 378 composition-linked genes.

## Evaluation (patients scored by models that never saw their outcomes)

Three different evaluations, reported separately: (1) the **nested procedure**, which may choose a different configuration in each fold, so it evaluates the method; (2) the **locked specification refit** without each cohort, whose configuration was chosen with all four cohorts' outcomes (optimistic); (3) the **final locked weights**, tested only in 31 GSE22762 U133A/B patients (same study as a training cohort; outcomes previously analysed for Models 1–2). Cohort-level estimates come first; pooled random-effects C 0.729 (0.668–0.789), I² 76%. Bootstrap intervals hold the fitted scores fixed, so they omit model-selection and fitting uncertainty.

- **Held-out C, Model 4 procedure** (nested leave-one-cohort-out; configuration chosen without the held-out cohort, so not always Model 4's own): 0.768 (GSE22762), 0.713 (ICGC), 0.792 (DFCI), 0.642 (GSE39671).
- **Held-out C, locked specification** (Model 4's configuration refit without each cohort; slightly optimistic because the configuration was chosen with all four): 0.802, 0.726, 0.790, 0.642.
- **Random-gene null** (step 19): random 1,000-gene sets fitted the same way reach mean C 0.743 / 0.730 / 0.774 / 0.625; the locked specification sits at the 99th / 39th / 86th / 91st percentile. The signal is a broad expression program, not a specific gene list.
- **CLL-map (held-out procedure scores):** HR 1.73 per SD (1.39–2.16) adjusted for IGHV, TP53, ATM, trisomy 12, del13q, NOTCH1, SF3B1, age and sex; 1.61 (1.27–2.04) when cell-composition scores are added as well. td-AUC 0.81 (2 y), 0.84 (5 y).
- **Added value, fully nested (step 24):** Model 4's recipe refitted inside each CLL-map training fold (no test-fold outcome anywhere) adds +0.050 C over IGHV + 12 genomic lesions/mutations + age + sex (+0.033 to +0.069), +0.046 over IGHV + CLL-map expression clusters (+0.030 to +0.062) and +0.025 over all three (+0.014 to +0.037). This score is trained partly on same-cohort patients; the score transported from other cohorts adds only about +0.01 beyond IGHV + clusters (exploratory, step 22), and a score trained on microarrays alone reaches C 0.589 in CLL-map and adds nothing.
- **Added value, separate 200-gene score (step 12/16):** +0.049 C over IGHV + genomics (+0.022 to +0.081); this is not Model 4. In a Cox model the score and the genomic panel each add to the other (likelihood-ratio p ≈ 1 × 10⁻⁶ and 3 × 10⁻⁶).
- **Subgroups (exploratory; report together):** mutated IGHV C 0.674 (n 217); unmutated IGHV C 0.551 (n 116).
- **IGHV:** largely tracks IGHV status (AUC 0.92–0.95 in three independent GEO cohorts), yet adds beyond IGHV in CLL-map (HR 1.84 per SD).
- **Final locked weights, separate patients** (31 GSE22762 U133A/B patients, 21 events, same study as GSE22762): C 0.645 (0.488–0.802). Not better than Model 1 (0.686); too small to be conclusive. The specification refitted without GSE22762 reaches 0.590 (0.426–0.745) here, so this result leans on GSE22762-trained information.
- **Without GSE22762** (step 25): held-out C GSE39671 0.610, ICGC 0.723, DFCI 0.786 (nested); CLL-map HR 1.82 per SD after IGHV + genomics. Headline conclusions do not depend on GSE22762.
- **Independent test attempt** (step 26): GSE123075 (63 Rai 0/I U-CLL) was planned in advance but is not feasible with public probe annotation; not scored.
- **Robustness** (step 19): held-out C is stable across composition cut-offs (mean 0.722 / 0.729 / 0.736 at |r| 0.3 / 0.4 / 0.5); no proportional-hazards departure in CLL-map (p 0.82 adjusted); better than Model 1 on the same patients in CLL-map (pooled +0.106, +0.062 to +0.158).
- **Training-only composition filter** (step 21): choosing the composition-linked genes from the training cohorts only gives the same held-out accuracy (mean C 0.736 procedure, 0.739 locked specification).
- **Beyond published expression clusters** (step 22): the transported score is independent of IGHV + CLL-map expression clusters (HR 1.44 per SD) but adds little discrimination beyond them (ΔC +0.010, CI includes 0; exploratory, superseded by the nested step 24 above).
- **Competing risk** (step 22): Fine-Gray subdistribution HR 1.67 adjusted for IGHV + genomics; conclusions unchanged.
- **Single-patient scoring** (step 21): standardising each patient with a fixed same-platform reference cohort keeps C (DFCI 0.792, ICGC 0.722, GSE22762 0.801, GSE39671 0.649), but absolute levels shift when the reference differs in sample type.
- **Partial CLL-IPI** (TP53, IGHV, age; stage and β2-microglobulin unavailable): C 0.658 vs 0.734 for the score; score HR 2.13 per SD after adjustment (p 5 × 10⁻¹⁹). Not compared with the complete CLL-IPI or IPS-E.
- **Calibration slope** (held-out): 1.95 / 1.36 / 1.46 (GSE22762 / ICGC / DFCI; predictions too cautious) and 0.32 (GSE39671; too extreme). The slope checks the scale of the linear predictor; the score ranks patients and gives no absolute treatment probability.

## Known limitations and risks
- Developed after the outcomes of all cohorts were known (post hoc), and chosen as the main model after the composition analysis. Needs an untouched external cohort.
- Needs a batch of samples for within-cohort standardisation, and is sensitive to case mix in that batch. Against a fixed same-platform reference, ranking is preserved but the mean score shifted by up to 2.76 SD between the two microarray cohorts.
- Cross-platform transfer is limited: trained on microarrays alone it reaches C 0.59 on RNA-seq.
- Benchmarked only against the CLL-IPI factors available in public data; the complete CLL-IPI and IPS-E (the relevant benchmark for early, asymptomatic CLL) could not be evaluated.
- The main analysis chose composition-linked genes from the expression of all four cohorts (transductive; outcome-free). A training-only filter gives the same results (step 21).
- Composition-linked genes were removed by a correlation threshold (|r| ≥ 0.4); weaker composition effects may remain (results are stable at 0.3 and 0.5).
- Random gene sets come close to the model, so individual gene weights should not be interpreted biologically.
- Confidence intervals leave out model-selection and fitting uncertainty.
- Much of the score is an IGHV-linked expression program (41 of the top 50 genes differ by IGHV status).
- 1,000 genes: a research model, not a compact clinical assay.
- Time runs from sampling in GSE39671 and CLL-map (stated). For GSE22762 the origin and pre-treatment status are not stated; internal checks are consistent with sampling, and results without GSE22762 are similar (step 25). Cohorts differ in centre, treatment era and follow-up. Absolute-risk calibration is not established.
- A single IGHV-associated gene (LPL) reaches C 0.63–0.78; Model 4 is better pooled (+0.038, 0.011–0.069) but not clearly within each cohort (step 23).
- Ethnicity and ancestry were not recorded in the source data, so performance across populations is unknown.

## Ethical considerations
De-identified public data. No new patient data were collected.
