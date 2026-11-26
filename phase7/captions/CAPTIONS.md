# Phase 7 figure captions

Publication captions follow Nature style (bold title sentence, then panel-by-panel description). HOSA captions are short (target ≤ 35 words) for 18–24 pt italic poster captions. Abbreviations: CI, confidence interval; FFS, failure-free survival; HR, hazard ratio; IPCW, inverse probability of censoring weighting; KM, Kaplan–Meier; TTT, time to treatment.

---

## Figure 1 | Study design, cohorts and evaluation architecture

**a**, Framework used in two separate investigations. Study A developed a 30-gene Ridge Cox model on GPL570 microarray data for source-defined time to treatment (TTT) in GSE39671 and scored it once, unchanged, in GSE22762. Study B refitted 29 mapped genes from the same signature on CLL-map RNA-seq data, alone and together with age and IGHV mutation status, to predict failure-free survival (FFS), a published composite endpoint, and scored each model once in a held-out Dana-Farber (DFCI) cohort. The two studies differ in platform, endpoint and fitted coefficients and are not pooled. **b**, Patients, events and censored observations in each cohort. Study B counts follow the locked eligibility rules (364 eligible; 3 records with zero follow-up excluded from the primary analysis). NHLBI (n = 10; 9 events, 1 censored) is descriptive only (hatched). **c**, Fully nested evaluation of the compact discovery procedure in GSE39671. Feature ranking (150 bootstrap resamples per partition), standardisation and penalty selection were repeated inside every training partition (15 inner and 5 outer ranking runs; 3,000 bootstrap fits, all successful), and each outer test fold was scored once: outer-fold C-index 0.672 ± 0.058 (mean ± sample s.d., n = 5 folds). External validation of the frozen September model is a separate analysis. The historical fixed-panel internal estimate (0.688 ± 0.067) is post-selection and is not presented as nested.

*HOSA:* Two separate studies used public CLL data. Study A tested a 30-gene model in an outside cohort. Study B asked whether genes add information to age and IGHV status.

---

## Figure 2 | Study A: 30-gene microarray signature and locked external validation in GSE22762

**a**, Measured expression of the 30 model genes in the 70 external samples (GEO series-matrix values on the log2 scale; probes collapsed to genes by median). Columns are ordered by the locked model risk score, so the left–right pattern reflects the model's ordering and is not an unsupervised subtype discovery. Rows follow the coefficient order in **b**. For display, each gene is shown as a z-score computed within GSE22762 (clipped at ±2.5); risk scores used the frozen development-cohort (GSE39671) standardisation. Tracks show the locked risk group and treatment status. **b**, Coefficients of the frozen Ridge Cox model (penalty 1.0), per development-cohort standard deviation of expression. Signs give the direction of association within the multivariable model and do not imply causal, risk-conferring or protective biology. **c**, KM estimates of the probability of remaining treatment-free by locked risk group (threshold: development-cohort median risk score; high n = 42, 28 events; low n = 28, 7 events). Shaded bands, pointwise 95% CIs (log–log Greenwood); ticks, censored observations; numbers at risk below. HR from univariable Cox regression of risk group; two-sided log-rank test. The low-risk curve's final drop at 5.4 years reflects a single remaining patient. **d**, Open circles, outer-fold C-indices of the fully nested discovery procedure; square and bar, mean ± sample s.d. across the five folds (fold-to-fold variability). Diamond and bar, external C-index with 95% CI from 5,000 bootstrap resamples (sampling uncertainty). The two intervals describe different quantities and are not directly comparable.

*HOSA:* In an outside cohort the locked model separated patients by time to first treatment (HR 3.95, 95% CI 1.63–9.57; C-index 0.72).

---

## Figure 3 | Study B: clinical–genomic integration for failure-free survival

FFS is a published composite endpoint and differs from the TTT endpoint in Study A. All models were fitted on ICGC (n = 253; 155 events) and scored once in the held-out DFCI cohort (n = 98; 44 events). **a**, Harrell's C-index of the clinical-only (age + IGHV), molecular-only (29 genes) and combined models; bars, 95% CIs from 5,000 patient bootstrap resamples; dashed line, chance (0.5). **b**, Paired bootstrap differences in C-index (same 5,000 resamples); bars, 95% CIs. The primary comparison (combined − clinical, +0.027; 95% CI −0.028 to +0.087) is statistically inconclusive, and all intervals include zero. **c**, KM estimates of FFS in DFCI for combined-model risk groups, using the locked ICGC training-median risk-score threshold (high n = 52, 35 events; low n = 46, 9 events). Shaded bands, pointwise 95% CIs (log–log Greenwood); ticks, censored observations; numbers at risk below. HR 5.00 (95% CI 2.39–10.47) from univariable Cox regression of risk group; two-sided log-rank P = 2.5 × 10⁻⁶. A significant association of the risk score with FFS is distinct from incremental value over age and IGHV.

*HOSA:* Adding 29 genes to age and IGHV status gave the highest C-index (0.733 vs 0.706), but the gain was not statistically established (95% CI −0.028 to +0.087).

---

## Figure 4 | Study B: censoring-adjusted accuracy, calibration and robustness in the held-out DFCI cohort

Models were fitted on ICGC only, with an ICGC Breslow baseline hazard and no recalibration in DFCI. **a**, Time-dependent AUC with IPCW at 1 year (10 events, 87 controls) and 3 years (29 events, 64 controls); point estimates (uncertainty intervals were not archived and are not shown). **b**, Brier scores at 1 and 3 years and integrated Brier score over days 33–1,096 (lower is better); point estimates without formal comparison. **c**, Three-year calibration of the combined model. Patients were grouped by ICGC-derived risk tertiles (n = 37, 25, 36). x, mean predicted 3-year FFS event risk; y, KM observed risk with 95% Greenwood (log–log) CI; diamond, all patients. Mean predicted risk was 43.0% versus 30.1% observed (95% CI 22.0–40.4%): the model overestimates absolute risk, most clearly in the lower and middle tertiles. **d**, Held-out C-index of the primary combined model (with 95% bootstrap CI) and three prespecified sensitivity analyses (point estimates): inclusion of three zero-follow-up records at 1 day, removal of the Y-linked genes EIF1AY and KDM5D, and addition of sex as a covariate. Paired differences are shown where archived. These analyses do not eliminate confounding by sex, cell composition or site.

*HOSA:* The combined model ranked risk well at 3 years but predicted 43% risk when 30% was observed, so absolute risk is overestimated. C-index changed little in sensitivity analyses.

---

## Figure 5 | Clinical problem, proposed translation workflow and disease adaptation (conceptual)

**a**, Conceptual illustration of different disease trajectories among patients with the same diagnosis and similar presentation. Curves are schematic and are not patient data. **b**, Proposed workflow linking standardised molecular measurement and clinical assessment to an integrated risk estimate. Solid boxes, steps evaluated retrospectively in this project; dashed boxes, steps not evaluated (clinician interpretation; prospective research on counselling and surveillance). No treatment recommendation is implied. **c**, The modelling procedure, not the fitted CLL gene signature, is proposed as adaptable. Applying it to follicular lymphoma, localised prostate cancer or other diseases with variable progression would require new disease-specific data, endpoint definition, feature discovery and independent validation; none has been performed.

*HOSA:* Our method, not our CLL genes, could be adapted to other diseases with variable progression. Each new disease would need its own data and validation.

---

## HOSA poster set (figures/poster, figures/poster_strict)

- **P1 Study design.** Two separate studies: Study A (microarray, time to treatment) and Study B (RNA-seq, failure-free survival).
- **P2 Study A validation.** The locked 30-gene model separated outside-cohort patients by time to first treatment (HR 3.95, 95% CI 1.63–9.57).
- **P3 Study B comparison.** Genes plus age and IGHV gave the highest C-index, but the added value was inconclusive (+0.027; 95% CI −0.028 to +0.087).
- **P4 Reliability.** At 3 years the combined model predicted 43% risk vs 30% observed: absolute risk is overestimated.
- **P6 Study B validation (optional alternative, poster set only).** In the held-out cohort the combined model separated patients by failure-free survival (HR 5.00, 95% CI 2.39–10.47).
- **P5 Framework.** The method, not the CLL genes, may be adapted to other diseases; each would need new validation.
