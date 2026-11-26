# HOSA CLL | E03 Locked Experimental Protocol v1.0

November 26, 2026 | Pre-performance protocol for E04–E08

Status: locked for planned analyses before fitting new models or inspecting their performance; administrative and endpoint eligibility summaries were inspected during E01–E03. This is an internal protocol, not a registered prospective clinical study. No new model results are asserted. Amendments must be dated, justified and made before viewing affected evaluation results; post-result changes are exploratory.

## 1. Separate investigations and hypothesis

Study A: retain September 24, 2026 frozen 30-gene GPL570 Ridge Cox TTT model and its verified external C-index 0.719790986. No coefficient, scaler, threshold, outcome or model selection change. E04 examines the complete compact-discovery procedure internally in GSE39671; it does not replace the frozen external model.

Study B: separate RNA-seq FFS extension of the prior gene panel. Primary question: does an RNA-seq-refitted, prespecified 29-gene panel add discrimination beyond age and IGHV mutation status in previously untreated, nontrial CLL? Hypothesis: combined minus clinical-only Harrell C-index is positive on the site-held-out DFCI cohort. Null/no convincing improvement: paired 95% CI includes zero or is wholly negative. No minimum positive result is guaranteed. This is neither locked 30-gene validation nor TTFT validation.

[Primary source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10084830/): Knisbacher et al. (2022), Clinical outcome modeling. Published FFS is a composite time from sequencing to treatment, applicable trial progression, or death; censor at last known event-free date. Separate untreated nontrial treatment-only analysis exists in the paper, but the required derived event dictionary is unresolved in the downloadable files. Do not relabel FFS as TTT or TTFT.

## 2. Input and cohort lock

Use the eight original files in CLL Map - Phase 4 Data, specifically the 5m5qqp export set: participants, treatments, biospecimens and samples; raw TPM gzip; original supplementary workbook; iCoMut TSV; ICGC ID mapping. Record SHA-256, sizes, code version and software versions. Keep raw files read-only. Do not publish individual-level clinical records in GitHub.

Eligibility: unique direct expression-column-to-participant match; tumor_type CLL; treatment_status_at_samp Untreated; exclude portal duplicate IDs CRC-0007, CRC-0011, CRC-0028, CRC-0033, DFCI-5053, JB-0010 and suspected MCL GCLL-0136; exclude UCSD (overlap concern) and GCLLSG (trial/site restriction); set_clinical_expression_clusters Yes; at least one of set_clinical_genomic_treatment_naive_mcll/ucll Yes. Retain complete binary IGHV and age_at_reference_sample, binary ffs and finite positive ffs_days. Verify supplementary inclusion, blacklist, one RNAseq record/participant and reference specimen consistency. No enrichment by outcome magnitude; no arbitrary expansion of unmatched samples.

Confirmed counts from preflight: 364 before positive-duration filtering (ICGC 255, DFCI 99, NHLBI 10), 361 after (ICGC 253: 155 events, 98 censored; DFCI 98: 44 events, 54 censored; NHLBI 10: 9 events, 1 censored). Three zero-day censored cases (2 ICGC, 1 DFCI) excluded; sensitivity includes them at one day, preserving status. All 364 have age and binary IGHV, one RNAseq sample record and untreated prior-treatment category. Distinct site labels support separation, not definitive person-level nonoverlap with historical datasets. Flag remaining specimen timing uncertainty.

Development ICGC only; DFCI whole-site holdout for primary evaluation; NHLBI descriptive only due to tiny N and one censor. No NHLBI data used in fitting. No test-driven transformations, recalibration, tuning, model choice, thresholds or outcome-driven panel changes. Holdout outcomes were previously inspected only for descriptive feasibility, not model performance; state this rather than claiming untouched outcome blinding.

## 3. E04 fully nested compact discovery (Study A)

Use the original aligned GSE39671 matrix and survival data, seeds 42, five stratified outer folds and three stratified inner folds (inner seed 42 + outer fold number). For each inner training subset, rank top 100 variance genes separately per bootstrap, draw 150 replacement resamples using seed 42, fit Ridge Cox penalty 3 (l1_ratio 0); count candidate and nonzero frequencies (abs coefficient >1e-8), sign consistency max positive/negative fraction across successful bootstraps, and mean absolute selected coefficient. Rank by selection frequency, then sign consistency, then mean absolute coefficient, all descending, gene symbol ascending for exact ties. Keep up to 30 genes with frequency ≥0.20; if fewer than 10 use first 10. Record all failures; fail run if any fold has fewer than 135 successful bootstraps. This mirrors the actual original code ordering, not the simplified manuscript phrasing. Repeat feature ranking from scratch within outer training for final fold fit; held-out rows never contribute to ranking or scaling.

Tune compact Ridge penalty only on inner held-out mean Harrell C-index, grid 0.1, 0.5, 1, 3, 5; ties within 1e-8 choose stronger penalty. Refit on each outer training subset with fold-specific panel and scaler. Report per-fold, mean ± sample SD, panel overlap and fit failures. Do not call it exact recreation of historical elastic-net grid: it is a deliberately prespecified Ridge-only nested extension. Compare descriptively with prior 0.6615 broader pipeline and 0.6876 post-selection estimate. External GSE22762 remains frozen; no reranking based on its results.

## 4. E05 models and preprocessing (Study B)

Gene panel fixed from September signature: SGCE, PPBP, CYP1B1, IL1B, CXCL8 (IL8 ENSG00000169429.6), HLA-DQB1, PLAUR, G0S2, SERPINB2, CSTA, TOX2, MAFB, CD14, S100A12, ATP1B1, HBB, LPL, HBA2, JCHAIN (IGJ ENSG00000132465.6), NRIP1, ZNF804A, EIF1AY, TUBB6, KDM5D, LILRA4, CRY1, GABRB2, LDOC1, METRNL. Omit LOC100509457, withdrawn and no validated equivalent. Verify one-to-one identifiers, finite nonnegative TPM, no duplicate sample/feature IDs. For each training split use log10(TPM+1), then training-only mean and population SD; constant features removed deterministically on training only and logged. Apply training parameters unchanged to corresponding held-out rows. No cohort-wide batch correction or rank transformation; RNA-seq refitting does not establish direct assay transfer.

Clinical-only: age at reference sample (continuous, training standardization) and unmutated IGHV indicator (binary, unscaled). Molecular-only: 29 mapped standardized genes. Combined: same genes + same two clinical predictors. All three use identical patients, follow-up and stratified five-fold inner CV within ICGC, seed 42; Ridge Cox Efron ties, penalty grid 0.01, 0.1, 0.5, 1, 3, 5, tuned independently by mean held-out Harrell C-index; tie within 1e-8 favors stronger penalty. Define penalty consistently with lifelines n-scaled sample-SD-adjusted L2 objective; document implementation and convergence. Refit once in full ICGC, freeze model, scaler, training median risk threshold and Breslow baseline cumulative hazard; evaluate DFCI once. If a required fit fails, log and apply the predeclared failure rule (no silently choosing successful folds); if all settings fail, halt and amend before evaluation.

Primary estimand: paired DFCI Harrell C-index difference (combined minus clinical-only). Secondary: molecular-only minus clinical-only, combined minus molecular-only, individual C-indices and training five-fold performance. Use 5,000 paired patient bootstrap draws with replacement, seed 20261126, percentile 95% CI; keep fitted models fixed, report invalid draws; CI conditional on fitted models, not full pipeline uncertainty. No significance claim unless primary CI lower bound >0. Secondary comparisons exploratory, report all regardless of direction. Training-median groups, KM and continuous HR per training-score SD are secondary descriptive results; do not use a test-derived threshold.

## 5. E06 censoring-aware evaluation and calibration

Use candidate horizons 1 and 3 years (365.25 days/year), not 5 years as primary. Report cases, controls, censored before horizon, number at risk and censoring survival. Evaluate only where both observed event cases and controls are at least 10 and Kaplan–Meier censoring survival at horizon ≥0.10; no extrapolation past support. Use cumulative/dynamic IPCW AUC, IPCW Brier at same horizons, and integrated Brier across a common supported grid from earliest positive time to max supported horizon. Estimate marginal censoring KM within evaluation cohort for its assessment; report censoring assumptions and training-distribution sensitivity if support permits. Same weights and observations across models. Baseline survival estimated only in ICGC; no DFCI recalibration in primary. Compare observed KM event probability with predicted risk in groups defined by ICGC risk tertiles; report sample sizes, uncertainty, calibration-in-the-large as observed minus average prediction and calibration slope only if fit stable. DFCI recalibration, if desired, is exploratory and not an independent validation. Apply analogous censoring-aware analysis to locked GSE22762 TTT scores if baseline survival and endpoint assumptions support it; retain source-time caveat and do not mix endpoints.

## 6. E07 robustness and scientific interpretation

Prespecified sensitivities: include the three zero-day censored observations at one day; exclude both Y-linked genes EIF1AY and KDM5D (27 genes), refit and tune in ICGC only; compare same held-out records and paired C-index differences; additionally age+IGHV+sex vs genes+age+IGHV+sex to evaluate whether observed gain persists after adding measured sex. Report IGHV subgroup and sex subgroup performance only for groups with ≥20 records and ≥10 events and ≥10 censored; otherwise show counts not a stable point estimate. Examine sample-composition and cohort-level expression shift descriptively, without adapting test preprocessing. Check proportional hazards using Schoenfeld residuals where identifiable; direction and association not causation. Audit enrichment background using measured eligible gene universe and BH correction within explicitly defined test families; report old and new analyses separately. Optional strict treatment-consistent subset exploratory only, not primary due to selection concern. No clinical utility or intervention claims.

## 7. E08 quality gates and freeze

Save versioned scripts, input hash manifest, eligibility flow, sample/site counts, feature mapping, per-fold decisions, tuning logs, fitted artifacts, locked predictions, metrics with uncertainty, figures and exact environment. Assert no overlapping IDs in development/holdout, training-only fit preprocessing, same patient order across model comparisons, no missing or negative values, valid outcome coding, deterministic seeds, finite coefficients and predictions. Independently reproduce key results and record any deviations. Null/negative findings retained. No private clinical records committed to GitHub; publish only methods, safe aggregate results and code in private repo as appropriate. Freeze the September historical baseline separately.

Success criteria: a defensible completed comparison even if there is no incremental gain; a positive statistically supported gain requires paired primary CI above zero. A modest or negative result is not grounds to change endpoint, split or gene panel after evaluation. State limitations: retrospective cohort, composite FFS vs TTT, missing clinical fields, site/assay differences, possible overlap with historical datasets, incomplete clinical risk index and no prospective utility.

## 8. Source and amendment register

[E01/E02 feasibility audit](https://docs.google.com/document/d/100iAh1wFK9HOtUpZe3nfGxcAQea6puO39n6nnMvKlzI/edit): verified input counts, endpoint discrepancies, candidate flow and clinical variables.

[September source of truth](https://docs.google.com/document/d/1I2BRszu8D3OcD65mFQSf8_4DUS4D-Gr2zOk-1G4OTw0/edit): frozen original research, independent reproduction and endpoint limitations.

[Original GitHub implementation](https://github.com/AaravTMehta/CLL-TTFT-Transcriptomic-Survival-Model): stability ranking and Cox model pipeline.

[CLL-map inputs](https://drive.google.com/drive/folders/14BZ9k5EPImigxkEul07AbX-i0p1_wVtM): original exported data, preserve unmodified.

Amendments: none at v1.0. Before executing, student/team should review definitions, decisions and limitations, retain contribution/AI assistance records where applicable, and understand the methodology. Any unresolved required data or implementation check stops the relevant experiment rather than changing the plan silently.

Source: https://docs.google.com/document/d/1j3Cvf3uxOv4AW2mRVz9fN1eDoVu2r6yJXMzJtBYL1EI/edit
