# Pre-registration Addendum 2 — Signature specificity, cell composition and added value beyond IGHV

Status: text approved by the author on Dec 3, 2026 (1:29 PM US Central). **OSF registration link: PENDING — to be added here once registered.** Addendum to https://osf.io/u5fsh and https://osf.io/vepmd. Embargo: same as earlier registrations (to 2027-06-02).
This file was committed before any analysis in this addendum (A2-1 to A2-6) was run.

---

## Title
Addendum 2 to osf.io/u5fsh and osf.io/vepmd: specificity, cell-composition dependence, and added value beyond IGHV of transcriptomic time-to-treatment signatures in CLL

## Summary

### 1. Why this addendum
The registered random-signature test (WP1, osf.io/u5fsh) found that the locked 30-gene Model 1 beats random genome-wide gene sets (p = 0.005) but not random 30-gene sets from the 100 most variable development genes (p = 0.55). A pre-specified program model (Model 2, osf.io/vepmd) was not better than Model 1 in CLL-map. This addendum asks a broader question: **is time-to-treatment (TTT) signal in CLL expression data specific to particular signatures, or a shared program that many gene sets capture similarly, and how much of it reflects IGHV status and non-tumor cell content?** Models 1 and 2 are used as fixed tools. Nothing registered earlier is changed, and all earlier analyses (including WP3, WP5) proceed as registered.

### 2. Status of knowledge at registration (honest disclosure)
**All analyses in this addendum are secondary/exploratory.** They are registered after the following results were known, so they cannot be confirmatory:
- WP1: results above (Null A mean C 0.558; Null B mean C 0.721, SD 0.029).
- WP4 (GSE22762 GPL570, n = 70): calibration slope 2.58 (95% CI 1.48–3.69); td-AUC 0.775 / 0.773 / 0.788 at 1 / 2 / 3 y.
- WP2a (GSE22762 U133A/B, n = 31, 21 events): C = 0.686 (Model 1), 0.715 (Model 2).
- WP2b (CLL-map ICGC + DFCI, n = 335, 178 events): pooled C = 0.613 (Model 1), 0.624 (Model 2); difference +0.011 (−0.005 to 0.029); score correlation r = 0.94.
- Model 1 is known to contain myeloid, platelet and red-cell genes (e.g., CD14, S100A12, IL1B, PPBP, HBB) (WP0 inventory).
- **Not yet run:** WP3a, WP3b, WP5 (osf.io/u5fsh). No composition scores, published-signature scores, or IGHV-adjusted models have been computed in any cohort.

### 3. Cohorts (unchanged from earlier registrations)
- Development: GSE39671 (n = 130, 67 events; purified CD5+CD19+ cells).
- External: GSE22762 GPL570 (n = 70, PBMC), GSE22762 U133A/B (n = 31, PBMC), CLL-map ICGC (n = 240) + DFCI (n = 95), RNA-seq.
- Cell source for each CLL-map cohort is recorded from CLL-map metadata/source papers before analysis. No eligibility changes.
- Scoring rules unchanged: within-cohort z-scoring; unmeasured genes = 0 (coverage reported); CLL-map C pooled and stratified by cohort; 95% CIs by patient bootstrap (2,000 resamples unless stated); seed 20261203.

### 4. Analyses

**A2-1 Cell composition (run first).**
Fixed marker sets (genes not measured in a cohort are dropped; a set is used only if ≥ 4 of its genes are measured):
- Myeloid/monocyte: CD14, LYZ, S100A8, S100A9, FCN1, VCAN, CSF1R, CD68, MNDA, CST3
- Platelet: PPBP, PF4, ITGA2B, GP9, TUBB1, GNG11
- Erythroid: HBB, HBA1, HBA2, HBD, ALAS2, CA1
- T/NK: CD3E, CD3D, CD2, GZMA, NKG7, CD247
- B-cell reference: CD19, MS4A1, CD79A, CD79B, PAX5, CD22
- Proliferation: MKI67, TOP2A, CCNB1, CDK1, BUB1, AURKA, TYMS, PCNA, MCM2, RRM2
- IGHV-associated: LPL, ZAP70, CRY1, SEPTIN10 (positive), ADAM29 (negative weight)

Score = mean within-cohort z-score of the set's genes. In each external cohort:
(a) C of each composition score alone;
(b) **residual analysis**: regress the Model 1 score on the myeloid, platelet, erythroid and T/NK scores (linear regression using expression only, no outcomes), then compute the C of the residual. Same for Model 2 and for every one of the 1,000 WP1-Null-B random sets.
- **Primary measure (CLL-map):** drop in C for Model 1 = C(score) − C(residual).
- Pre-specified reading: drop < 0.03 = composition does not explain the signal; 0.03–0.05 = partly; ≥ 0.05 = mostly.
- The same reading is applied to the median random set.

**A2-2 Multicohort specificity.**
Gene pool = genes measured in GSE39671 and in all three external cohorts (intersection). Random 30-gene sets are drawn from four pools, 1,000 sets each:
- (A) all pool genes;
- (B) top-100, (B2) top-200, (B3) top-500 by development variance;
- (D) variance- and mean-matched: each Model 1 gene is replaced by a random gene from the same development-variance decile × mean-expression tertile bin.

Each set is fitted only on GSE39671 with the Model 1 pipeline (within-cohort z-score, Ridge Cox, penalizer 1.0, l1_ratio 0) and scored unchanged in each external cohort.
- Report: C of Model 1 and Model 2, null mean/SD/95th percentile, percentile rank, empirical p = (1 + #null ≥ observed)/1,001 with Monte Carlo SE.
- **Primary:** Model 1 vs pool D in CLL-map.
- **Equivalence (CLL-map, pool D):** 1,000 patient bootstraps × the first 200 pool-D sets; difference = C(Model 1) − mean C(random). "Practically equivalent" only if the 90% CI lies within ±0.03 (two one-sided tests). Non-significance alone is never called equivalence.

**A2-3 Published signatures.**
Named signatures (no others added):
1. Bou Samra et al. 2014 (20-gene GE risk score);
2. Herold et al. 2011 (PS.8);
3. Abrisqueta et al. 2022 (CLL15).

Implementation:
- *Exact* = published genes + published weights/formula.
- *Reconstructed* = published genes + published effect directions, equal-weight sign-sum of within-cohort z-scores.
- If directions are unavailable, the signature is dropped and the reason reported. Which form was used is recorded before scoring.

Independence: a cohort used to develop a signature is **not** counted as an independent test. Known so far: GSE22762 (all platforms) = Herold development; GSE22762 GPL570 and GSE39671 = Bou Samra cohorts. The source papers are checked and the full mapping recorded before scoring.

For each signature in each independent cohort:
- C (95% CI);
- rank within its own size-matched pool-D null (random genes; signs from univariate Cox direction in GSE39671; same sign-sum scoring; nulls evaluated only in external cohorts);
- Spearman correlation with Model 1, Model 2 and the composition scores;
- C within IGHV-mutated and IGHV-unmutated patients (CLL-map).

Holm correction across signatures for the null-rank p-values.

**A2-4 Redundancy.**
- (a) Size curve: random sets of 5, 10, 15, 30, 50, 100 and 200 genes from the development top-500-variance pool (intersection genes), 200 sets per size, Model 1 pipeline, scored in U133A/B and CLL-map. Report the median and IQR of C. "Plateau by 30 genes" = median C at 30 within 0.01 of the median at 200 (CLL-map).
- (b) PCA on GSE39671 top-500-variance genes (z-scored). PC1–PC3 loadings fitted in development and projected into the external cohorts. Signs oriented so higher = higher development hazard. C of each PC in each external cohort.
- (c) Spearman correlation matrix in CLL-map: Model 1, Model 2, published signatures, PC1–3, composition scores, IGHV (as AUC), and CLL-map expression clusters if per-patient labels are available in CLL-map files (labels used as published, not refitted).

**A2-5 Added value beyond IGHV (extends registered WP3b).**
CLL-map ICGC + DFCI, patients with known IGHV (n = 333). All models are Cox, stratified by cohort, on the same patients:
- IGHV;
- Model 1; Model 2;
- IGHV + Model 1; IGHV + Model 2;
- if available: expression cluster; IGHV + cluster; IGHV + cluster + Model 1.

Report: likelihood-ratio tests for nested models; HR per SD of score; ΔC with paired bootstrap 95% CI; td-AUC at 2 and 3 y; integrated Brier score to 3 y. Because the combined models are fitted in CLL-map, ΔC, td-AUC and Brier score are **optimism-corrected** (Harrell bootstrap, 200 resamples). C of Models 1 and 2 within IGHV-mutated and IGHV-unmutated patients separately.
- **Primary:** IGHV + Model 1 vs IGHV.
- "Adds beyond IGHV" = LR p < 0.05 **and** the optimism-corrected ΔC 95% CI excludes 0.
- "Clinically meaningful" = additionally, ΔC ≥ 0.02.
- An "IPS-E-like" comparison (unmutated IGHV, ALC > 15×10⁹/L, palpable nodes) is run only if ALC and lymph-node data exist in CLL-map files. Because time origin is sample date and not all patients are early-stage, it is labelled "IPS-E-like", never a formal IPS-E validation. No decision-curve analysis.

**A2-6 Cross-cohort differences (descriptive).**
- Case-mix table per cohort: platform, cell source, time origin, median follow-up, event rate, % IGHV-unmutated where known, genes measured.
- Bootstrap test of the difference in Model 1 C between GSE22762 GPL570 and CLL-map (independent resampling). No preprocessing or weights are changed after seeing any outcome.

### 5. Pre-specified interpretation rules
- **Claim 1, "signal is not signature-specific":** only if Model 1 is within the pool-D null (p ≥ 0.05) in ≥ 2 of 3 external cohorts **and** the A2-2 equivalence test passes in CLL-map. If the first part holds but equivalence fails, report "no evidence of specificity; equivalence not established."
- **Claim 2, "largely IGHV-linked":** only if A2-5 does not meet "adds beyond IGHV", **or** Model 1 C is < 0.58 within both IGHV subgroups.
- **Claim 3, "partly/mostly cell composition":** per the A2-1 thresholds.
- **Framing rule:** if none of Claims 1–3 is supported, the manuscript reverts to a conventional validation framing (osf.io/u5fsh). All analyses in this addendum are still reported (supplement at minimum).

### 6. Multiplicity
One primary test per analysis (A2-1 drop in C in CLL-map; A2-2 pool-D p in CLL-map; A2-3 Holm-corrected null ranks; A2-5 LR test). Everything else is descriptive, with CIs.

### 7. Rules
- No new cohorts.
- No new prediction model (no "Model 3").
- No tuning of any choice against external outcomes.
- Marker lists, signature lists and thresholds above are fixed.
- Deviations are reported with reasons.
- Code and outputs are committed to the repository with a results-freeze tag. An independent re-run checks the headline numbers before writing.
