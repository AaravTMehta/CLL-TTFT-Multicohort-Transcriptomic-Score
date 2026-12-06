# Addendum 4: analysis plan for an independent test of the locked Model 4 in GSE123075

Written Dec 6, 2026 and committed to this repository **before any GSE123075 expression value was linked to any
patient's outcome group**. It follows the draft Addendum 3 (`ADDENDUM3_DRAFT.md`) except where stated under
"Deviations". Commit time on GitHub is the time stamp of this plan. It has not been registered on OSF; registering
this text unchanged before reading the result is recommended but is the author's decision.

## What had been seen before this plan was written

- GEO series record of GSE123075 (Mayo Clinic; PMID 30713603): title, summary, design, platform GPL21827 (Arraystar
  Human LncRNA microarray v4, Agilent 8 x 60K, single colour), and the two group sizes from the design text
  (34 progressive, 29 indolent).
- The series-matrix value table (probe IDs and numbers) and the platform table (probe IDs and 60-mer sequences, no
  gene symbols), opened only to check their format.
- The raw Agilent file of one sample (GSM3494690), to look for gene names (none).
- Nothing that links any sample's expression to its group. No score, statistic or plot has been computed.

## Cohort

- GSE123075: 63 patients with Rai stage 0/I CLL and **unmutated IGHV**, peripheral-blood mononuclear cells collected
  within 2 months of diagnosis.
- Groups (GEO "time to first treatment"): progressive disease (PD) = first treatment less than 2 years after
  diagnosis (n = 34); indolent disease (ID) = untreated 5 years or more after diagnosis (n = 29).
- Never used by this project. It shares no centre with the development cohorts (UCSD, Munich, ICGC Spain, Dana-Farber).

## Model (frozen)

- Model 4, `models/model4_locked/model4_locked_weights.csv`,
  SHA-256 `dbbeb31763af02d4e3e6f48b9cb0d9c2fd2f59c10cc9690646ea59980ce47bab`. No refitting, recalibration or gene
  re-selection.
- Score: `cllttft.models.score(X, model4(), mode="within")` (genes z-scored within GSE123075; unmeasured genes 0).

## Pre-processing (fixed now)

1. Expression: the submitter-normalised log2 values in `GSE123075_series_matrix.txt.gz` (all 63 samples).
2. Probe to gene: the gene-symbol column of the submitter's annotation in the supplementary file
   `GSE123075_foldchange.txt.gz`. Only the probe-ID and gene-symbol columns are read, by code; its fold-change and
   p-value columns are dropped unread. Only mRNA (protein-coding) probes are used. Gene = median of its probes.
   If that file does not annotate at least 90% of the series-matrix mRNA probes (a sign that it is a filtered,
   outcome-selected list), it is not used and the test is reported as not feasible with public annotation.
3. Feasibility gate (Addendum 3): at least 70% of the 1,000 Model 4 genes measured. If not met, no score is computed
   and the test is reported as not feasible.

## Primary analysis

- Endpoint: PD (1) vs ID (0). With two extreme groups, Harrell's C equals the AUC.
- H1: AUC of the Model 4 score > 0.5. Estimate with 95% CI from 5,000 patient bootstrap resamples stratified by
  group (seed 20261206); one-sided Mann-Whitney p.
- Success = lower 95% bound > 0.5.

## Secondary analyses (all pre-specified)

1. LPL alone (higher expression = earlier treatment, the step 23 literature direction) and the paired difference
   Model 4 minus LPL (same bootstrap draws).
2. Locked Model 1 on the same patients, and paired difference Model 4 minus Model 1.
3. Model 4 AUC compared with the distribution of 1,000 random sets of 1,000 measured genes, each scored with the
   Model 4 weights permuted over its genes (seed 20261206): percentile of the observed AUC.
4. Gene coverage and the share of Model 4's total absolute weight that is measured.

## Interpretation fixed in advance

- All patients have unmutated IGHV, the subgroup in which the score was weakest in CLL-map (held-out C 0.55
  procedure, 0.61 locked specification). An AUC of about 0.55–0.65 is therefore the expected range, and a null result
  would be consistent with the development data. This is a hard, narrow test, not a general validation.
- The extreme-group design (treated within 2 years vs untreated for 5 or more) inflates AUC relative to a C-index
  in an unselected cohort; results are not comparable in size to the held-out C values.
- Time is counted from diagnosis; samples were taken within 2 months of diagnosis, so the origin is close to sampling.
- Precision: with 34 vs 29 patients the 95% CI half-width is about ±0.14; the test can detect a strong effect only.
- No clinical covariates are public for this series, so no adjusted analysis is possible.

## Deviations from draft Addendum 3

- Binary extreme-group endpoint instead of censored TTFT (the only outcome GEO provides).
- 34 events in a selected design; IGHV-unmutated only, so the within-IGHV secondary analysis of Addendum 3 does not
  apply.

## Reporting

All results are reported whatever their direction, in `results/26_gse123075_independent_test/`, with any deviation
from this plan.
