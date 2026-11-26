# CLL HOSA | Phase 4 Scientific Results and Freeze v1.0

November 26, 2026 | Core experiments E04–E08

Disposition: Core scientific experiments completed under E03 v1.0, with explicit deferred enrichment reanalysis and exact historical Colab replay. Freeze the September original TTT model separately from the new RNA-seq FFS extension. No model or endpoint was selected using held-out predictive performance. Results support prognostic association and a promising but statistically inconclusive incremental gain; not clinical readiness.

## 1. Study A: original model and fully nested evaluation

The September locked 30-gene Ridge Cox microarray model is unchanged: development 130 untreated CLL patients, GSE22762 external 70 samples, external C-index 0.719790986 (95% CI 0.619713308–0.814233311), high/low HR 3.9491 (1.6296–9.5699), log-rank p 0.00104315. TTT endpoints are source-defined; external person-level uniqueness and explicit source event codebook remain unverified.

E04: repeated complete feature ranking in 15 inner training partitions and 5 outer training partitions, 150 bootstrap fits per partition, all 3,000 successful. Ridge-only prespecified tuning. Outer fold C-indices: 0.701357466, 0.607287449, 0.689795918, 0.742489270, 0.618025751. Mean 0.671791171, sample SD 0.057549997. Selected penalties 5, 3, 1, 5, 5. Fold panels overlap original by 24, 22, 20, 21, 22 genes. This evaluates full compact-discovery procedure; separate from historical broader nested 0.6615 and fixed-panel post-selection 0.6876. It does not replace the original frozen external model or claim statistically superior internal performance.

## 2. Study B: independent-site RNA-seq FFS extension

CLL-map direct matched eligible population: 364 untreated, nontrial candidates, 361 positive durations (208 events, 153 censored). ICGC development 253 (155 events, 98 censored); DFCI holdout 98 (44 events, 54 censored); NHLBI exploratory 10 (9 events, 1 censored). Three zero-day censored records excluded primary; sensitivity includes at one day. All 364 verified against supplementary membership, no patient blacklist or same-patient flag; one RNAseq record and one linked blood biospecimen each. Age and binary IGHV complete. Site separation is not definitive historical person-level nonoverlap. Outcomes inspected descriptively before modeling, no model performance used in cohort decisions.

Use published FFS composite, not TTFT. Treatment-only outcome reconstruction unresolved. RNA-seq refit on fixed 29 mapped genes (omit withdrawn LOC100509457; CXCL8/IL8 and JCHAIN/IGJ aliases). Train-only log10(TPM+1) standardization, clinical age plus binary IGHV, Ridge Cox Efron ties, stratified 5-fold tuning exclusively ICGC; DFCI score once. Clinical comparator is not IPS-E or CLL-IPI. No cohort-wide batch adjustment or test recalibration. No constant features removed.

E05 DFCI clinical-only C-index 0.705910543 (95% CI 0.626913061–0.780784658); molecular-only 0.723642173 (0.645251322–0.798128684); combined 0.733226837 (0.654626710–0.808832945). Selected Ridge penalties 5, 0.5, 0.5; respective ICGC five-fold tuning means 0.681225994, 0.688220938, 0.705905154. No tuning on DFCI.

Primary paired difference combined minus clinical: +0.027316294 (95% CI −0.027580462 to +0.087246057); 5,000 valid paired patient bootstrap draws. Molecular minus clinical +0.017731629 (−0.054694637 to +0.092595522). Combined minus molecular +0.009584665 (−0.016186630 to +0.036103286). The combined model has the largest point estimate, but the primary hypothesis is not statistically established. Intervals conditional on fitted models.

Combined score association: continuous HR per ICGC score SD 2.249840458 (95% CI 1.661048626–3.047341305; p 1.62348e-7). Training-median groups HR 4.997232303 (95% CI 2.386154248–10.465513999); log-rank p 2.486779e-6. Rank Schoenfeld score PH test p 0.94143, binary p 0.37549; no detected violation, not proof. Significant score association is distinct from incremental superiority.

## 3. E06 censoring-aware evaluation

DFCI 1-year: 10 events by horizon, 87 controls, 1 censored early, censoring survival 0.9890; 3-year 29 events, 64 controls, 5 censored early, censoring survival 0.9344. Both meet support thresholds. Evaluation-cohort marginal KM censoring weights, Breslow baseline learned only from ICGC.

Clinical / molecular / combined: 1-year IPCW AUC 0.776683 / 0.716030 / 0.733125; 3-year 0.788254 / 0.796933 / 0.812073. 1-year Brier 0.100127 / 0.104696 / 0.096716; 3-year 0.213773 / 0.190682 / 0.174291; integrated Brier over days 33–1095.75 = 0.139853 / 0.133184 / 0.124329. No claim of statistically significant differences for secondary measures.

Overall observed KM failure risk 1-year 0.102381 (95% CI 0.056437–0.181939); 3-year 0.301120 (0.219912–0.403612). Combined mean predictions 0.210698 and 0.430242; overestimates at both horizons. All models overpredict on average. Calibration slopes clinical 11.81694 (strong shrinkage and poor calibration; descriptive), molecular 1.22737, combined 1.29326. Combined training-tertile DFCI groups 37, 25, 36; 3-year observed 0.054826, 0.160000, 0.641026; mean predicted 0.257019, 0.382272, 0.641589. Greenwood intervals in archive; boundary estimates flagged. No clinical risk estimate use without further validation and calibration.

Historical GSE22762 exploratory censoring-aware TTT: 1-year AUC 0.775568, 3-year 0.788018; Brier 0.214248, 0.211508; integrated Brier 0.207462. Absolute-risk interpretation limited by source cohort treatment-history/endpoint differences. Do not compare FFS and TTT performance as interchangeable.

## 4. E07 sensitivity and limitations

Combined primary C 0.733227; zero-day inclusion 0.733227; remove EIF1AY/KDM5D (27 genes) 0.732907; sex-added combined 0.734185. Paired 27 vs 29 gene combined delta −0.0003195 (95% CI −0.016984 to 0.017258); sex-adjusted combined vs sex-adjusted clinical +0.023003 (−0.032579 to 0.084223). No substantial dependence on two Y-linked genes detected, but sex/cell composition confounding not eliminated. Sex and IGHV subgroup results archived, descriptive; unmutated subgroup lacks required censoring support. NHLBI C estimates exploratory only (N=10, 1 censor): clinical 0.7111, molecular 0.8, combined 0.8; not confirmatory.

Gene-expression site shifts are substantial for CD14, CYP1B1 and CSTA (DFCI minus ICGC means in ICGC SD units 3.20, 2.92, 2.22). Blood biospecimen label does not establish identical cellular composition. Do not infer causal pathway effects. Original Notebook 10 Enrichr call lacks an explicit measured gene background; full versioned libraries and tested-term universe unavailable in runtime. Measured-universe over-representation/BH reanalysis deferred. Exclude enrichment as a main poster finding unless independently reanalyzed; older directional enrichment remains exploratory.

## 5. E08 verification and freeze

Independent statsmodels Efron objective gradient check for all three fits: maximum absolute gradients approximately 1.08e-8, 1.10e-5, 1.17e-5. Recomputed stored predictions from model artifacts (max absolute difference ≤1.12e-16) and C-index with independent pair-count loop (3,130 comparable pairs; clinical 2,209.5, molecular 2,265, combined 2,295 concordant-equivalent). All comparisons identical participant order; site sets disjoint; finite coefficients; matched event/time records. Bootstrap, fold outputs, calibration, sensitivity and exact input SHA-256 manifest archived. Python 3.13.5; NumPy 2.3.5; pandas 2.2.3; SciPy 1.17.0; scikit-learn 1.8.0; statsmodels 0.14.6. Independent implementation of Ridge Cox, not original lifelines environment. No independent full E04/E05 replay beyond numerical verification.

Core phase 4 complete for poster planning; deferred items: exact historical pinned Colab replay, full measured-background enrichment rerun, treatment-only CLL-map endpoint and unchanged 30-gene cross-platform transport. Keep these limitations visible. No further model optimization to chase performance; preserve negative results. A phase 5–8 narrative can focus on transparent prognostic research and clinical integration, not claims of a first-of-kind signature, proven incremental benefit, or clinical implementation.

## 6. Sources and artifacts

[E03 locked protocol (pre-performance).](https://docs.google.com/document/d/1j3Cvf3uxOv4AW2mRVz9fN1eDoVu2r6yJXMzJtBYL1EI/edit)

[E01/E02 feasibility and endpoint audit.](https://docs.google.com/document/d/100iAh1wFK9HOtUpZe3nfGxcAQea6puO39n6nnMvKlzI/edit)

[September scientific source of truth (historical baseline).](https://docs.google.com/document/d/1I2BRszu8D3OcD65mFQSf8_4DUS4D-Gr2zOk-1G4OTw0/edit)

[CLL-map original publication and data.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10084830/)

Reproduction package CLL_HOSA_Phase4_Results.zip delivered in conversation; retain in research archive. Contains scripts, aggregate JSON, logs, frozen model parameters and deidentified holdout predictions. Raw input files remain in original Drive folder; no patient-level data pushed to GitHub.

Source: https://docs.google.com/document/d/1NXM7AtTI-0fsdUug4ymhGOAFe1xH0RPpfGiU8Haqi3I/edit
