# Addendum 3 (DRAFT, not registered): prospective external validation of the locked Model 4

Draft written Dec 4, 2026, before any new cohort was requested or scored. To make the next validation pre-specified,
register this text on OSF (as an addendum to osf.io/u5fsh) before receiving any new data.

## 1. Model being tested (frozen)
- Model 4, locked Dec 4, 2026: `models/model4_locked/model4_locked_weights.csv`,
  SHA-256 `dbbeb31763af02d4e3e6f48b9cb0d9c2fd2f59c10cc9690646ea59980ce47bab`.
- Score: `cllttft.models.score(X, model4(), mode="within")`: genes z-scored within the new cohort, unmeasured genes
  contribute 0. No refitting, recalibration or gene re-selection of any kind.

## 2. Eligible cohorts
- Untreated CLL patients with gene-expression data (microarray or RNA-seq) from blood or purified CLL cells, sampled
  before first treatment, with time to first treatment (TTFT) from sampling.
- Not previously used by this project: GSE39671, GSE22762 (all platforms), CLL-map ICGC and DFCI are excluded.
- Candidate: O-CLL1 (GSE40570; outcome data on request from the investigators).
- Minimum: 30 treatment events; at least 70% of the 1,000 model genes measured.

## 3. Primary hypothesis and analysis
- H1: Harrell's C of the Model 4 score for TTFT is > 0.5.
- Primary analysis: C with 95% bootstrap CI (2,000 resamples). Success = lower CI bound > 0.5.
- Pre-specified benchmark: C > 0.65 is reported as "replicated at development-level accuracy"; otherwise "prognostic,
  weaker than in development" (if H1 holds) or "not replicated".

## 4. Secondary analyses (all pre-specified)
1. Cox HR per SD, unadjusted and adjusted for IGHV status, TP53 aberration and age (and stage, β2-microglobulin,
   CLL-IPI or IPS-E where available); likelihood-ratio test of the score.
2. Within mutated and unmutated IGHV: C and log-rank test across score tertiles (tertiles within the cohort).
3. Comparison with locked Model 1 on the same patients (paired bootstrap of ΔC).
4. Calibration slope of the linear predictor; time-dependent AUC at 2 and 5 years where ≥ 10 events and ≥ 10
   event-free patients remain.

## 5. Reporting
All results are reported whatever their direction, with the cohort's gene coverage and any deviation from this plan.
