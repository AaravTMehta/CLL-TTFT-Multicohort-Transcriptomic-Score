# OSF Pre-registration — FINAL (anonymized; paste into OSF "Open-Ended Registration")
_Paste the text below into the form fields. Do not attach files. Contains no author names or institutions._

---

## Title
External validation, specificity, and IGHV dependence of a locked 30-gene transcriptomic model for time to treatment in chronic lymphocytic leukemia

## Summary (paste everything below into the summary field)

### 1. Background and the locked model
A 30-gene Ridge Cox model (lifelines CoxPHFitter, penalizer 1.0, l1_ratio 0) for time to first treatment (TTT) in chronic lymphocytic leukemia (CLL) was developed in GEO series GSE39671 (n = 130; 67 events) and externally validated in 70 GSE22762 Affymetrix U133 Plus 2.0 (GPL570) samples (35 events): external Harrell's C = 0.7198 (95% bootstrap CI 0.6197–0.8142); development-median risk groups HR = 3.95 (95% CI 1.63–9.57), log-rank p = 0.00104. Preliminary results appeared as a conference abstract.

The model is locked. Genes, coefficients, standardization parameters and the development-median threshold (−0.05566) will not change. SHA-256 of the locked files:
```
52f3ee15153b9f66c15036f2ff29fe4fe861d6dde19377ba8eda82d0ef06ed10  compact_cox_elastic_net_best_params_gse39671.json
225607c64628ecaf54b830c858baf044f359ab74ba258ff1850ed0056a575ec3  compact_cox_elastic_net_coefficients_gse39671.csv
43b6883972d59efcd82e789e6ce9db2eda35cc1c848629d5b3815422f3ee92b4  compact_cox_elastic_net_feature_list_gse39671.json
ef83d88e4ffd29d6609218ead869d4063dbcb4b018cfb7adbbcdb28357896ef5  compact_cox_elastic_net_manifest_gse39671.json
acedf5a4e7fc71242b3c986f28a6dc763fdd3991f0e51a3b5f1481e50ddf45fb  compact_cox_elastic_net_model_gse39671.joblib
dfd353e3a1ef3c8c1f3a55d0b70c667aa89b94489062fa5ff0ee8050ac1b6765  compact_cox_elastic_net_scaler_gse39671.joblib
6083d4b7b26e0bf60e0e6f722e10015bf830db2538c8e461ba2ec12d7d4d40de  compact_gse22762_external_validation_checkpoint_locked.json
fc598b9b3b6272936decdcd6c5ed685d912acd7d1ae8452bafc08b5768c79f94  compact_gse22762_external_validation_metrics_locked.json
```

### 2. What was already done or seen before this registration (disclosure)
- Outcomes already seen: all 130 GSE39671 patients and the 70 analysed GSE22762 GPL570 patients.
- Completed earlier and **not** pre-registered: whole-development nested CV (C = 0.6615 ± 0.0395); post-selection fixed-panel CV (C = 0.6876 ± 0.0666); a fully nested compact-discovery analysis in GSE39671 (5 outer folds, 3,000 bootstrap fits; C = 0.6718 ± 0.0575).
- In CLL-map (ICGC and DFCI cohorts), **failure-free survival** — a different composite endpoint — was previously analysed using an independently **refitted** 29-gene RNA-seq panel with age and IGHV (combined vs clinical C difference +0.0273, 95% CI −0.0276 to +0.0872). The locked 30-gene score has never been applied to CLL-map, and time to treatment was never analysed there.
- A data audit (Dec 2, 2026) recorded only field availability, sample counts and event counts in new cohorts. No new patient was scored with the model.

### 3. Research question
Does the locked model (a) perform better than random gene sets of the same size, (b) generalize to additional patients and platforms, and (c) carry prognostic information beyond IGHV mutation status?

### 4. Common methods
- Harrell's C (higher score = higher hazard). Bootstrap CIs: 5,000 resamples. Seed 20261202. Python, lifelines.
- New cohorts: each locked gene is z-scored within its cohort (or within platform batch); a gene with no measurement is set to z = 0 and the number missing is reported. The locked coefficients are applied unchanged. C-index is primary. The development-median threshold is applied as a secondary analysis and labelled "not fully locked" because of within-cohort standardization.

### 5. Analyses

**WP1 — Specificity (random-signature null).** H1: the locked model's external C (0.7198, GSE22762 n = 70) exceeds the 95th percentile of random 30-gene models. Null A: 1,000 random 30-gene sets from all genes present in both cohorts. Null B: 1,000 random 30-gene sets from the development top-100-variance pool. Each set: Ridge Cox (penalizer 1.0, l1_ratio 0) fit on all 130 development samples with development standardization, scored in the same 70 samples. Report empirical p = (1 + #null ≥ observed)/1001 per null and a histogram. p < 0.05 = specific; otherwise reported as not specific to the selected genes.

**WP2 — Expanded external validation.** H2: C > 0.5 with a 95% bootstrap CI excluding 0.5, in each cohort.
- WP2a — GSE22762 U133A + U133B (GPL96 + GPL97): 31 patients with TTT (21 events); none overlap the 70 GPL570 patients. Probes mapped to genes with the GEO platform annotation; multiple probes per gene collapsed by median; the U133A and U133B arrays of the same patient combined. 30/30 genes available. The 37 GPL570 samples without TTT annotation in GEO are excluded.
- WP2b — CLL-map RNA-seq. Eligibility: RNA-seq available; untreated at sampling; ICGC or DFCI cohort; no treatment starting on or before the sample day. Excluded: UCSD (same centre as the development cohort; possible patient overlap), GCLLSG and NHLBI (sampled at or near treatment start), MDACC (no eligible samples). Eligible: 335 patients, 178 events (ICGC 240/131; DFCI 95/47). TTT: event = first treatment starting > 0 days after the sample; otherwise censored at last follow-up; death without treatment censored. Expression: log2(TPM + 1), z-scored within each cohort. 29/30 genes map (LOC100509457 unavailable → z = 0). Results reported per cohort and pooled (Cox stratified by cohort).
- Hard cap: 8 hours of mapping work per platform; failure is reported.

**WP3 — IGHV dependence.** H3: the score is associated with IGHV status but does not reduce to it.
- WP3a (association): AUC of the locked score for unmutated vs mutated IGHV, with 95% CI, in GSE28654 (U133 Plus 2.0; 89 patients with unambiguous labels — the 23 "mutated or unmutated" samples are excluded), GSE51529 (HuGene 1.0 ST, CLL samples only; non-CLL controls and IGHV "nd"/missing excluded; GSE38611 not used separately because GSE51529 contains it), GSE9992 (U133A; first array per patient; 28/30 genes), and CLL-map eligible patients with IGHV. Fixed interpretation: AUC < 0.70 weak association; 0.70–0.85 partial overlap; ≥ 0.85 the score largely tracks IGHV (then reported as a main finding).
- WP3b (added value): in CLL-map (ICGC + DFCI), Cox(TTT ~ score + IGHV), stratified by cohort; likelihood-ratio test for adding the score to IGHV; change in C-index with bootstrap CI. Secondary: the same with age added.
- WP3c: list signature genes that are established IGHV surrogates (e.g., LPL).
- Known limitation stated in advance: about a third of the signature genes are expressed mainly by myeloid cells, platelets or red cells; IGHV cohorts using purified CLL B cells may show attenuated scores for technical rather than biological reasons.

**WP4 — Calibration and time-dependent discrimination.** Calibration slope: Cox(TTT ~ unscaled external linear predictor) in GSE22762 (n = 70); slope ≈ 1 well calibrated, < 1 overfitting. Cumulative/dynamic IPCW time-dependent AUC at 1, 2 and 3 years, only at horizons with ≥ 10 events. Absolute-risk calibration is not attempted because time origins differ between cohorts.

**WP5 — Fully nested gene ranking.** The 150-bootstrap Ridge ranking (top-100-variance pool, top 30 retained) is moved inside each outer fold; 10 repeats × 5 folds in GSE39671. Report mean C, SD and 95% interval as the primary internal estimate of the full procedure, alongside the earlier 5-fold result disclosed in Section 2.

**WP6 — Published comparator signatures.** Eligible: a published gene list with weights or scoring formula, not trained on the test cohort. The Herold 8-gene score (trained on GSE22762) is tested in GSE39671. No refitting; signatures without published weights are excluded with the reason stated. Same metrics as the 30-gene model where data allow; descriptive comparison only.

**Retained existing analyses (reported, not re-tuned):** external C with 5,000-bootstrap CI; continuous and grouped HRs; Schoenfeld tests; Y-linked (EIF1AY, KDM5D) sensitivity; Ridge/EN/LASSO descriptive benchmarks; directional pathway enrichment.

### 6. Rules
No new feature selection on any validation cohort; no change to the locked model. Inclusion rules above are fixed before any new outcome is analysed. Every analysis here is reported, including unfavourable results. Any deviation is reported with its reason.

### 7. Data
Public, de-identified data only: GEO GSE39671, GSE22762, GSE28654, GSE51529, GSE9992; CLL-map (Knisbacher et al., Nature Genetics 2022) participant, treatment and RNA-seq files. No new human-subjects data are collected.
