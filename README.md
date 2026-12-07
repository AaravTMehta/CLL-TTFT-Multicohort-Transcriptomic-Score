<p align="center">
  <img src="docs/assets/banner.svg" width="100%" alt="CLL-TTFT: real chronic lymphocytic leukemia blood-smear photos, slowly moving as under a microscope">
  <br><sub>Real CLL blood smears by <a href="https://commons.wikimedia.org/wiki/File:Chronic_lymphocytic_leukemia.jpg">Mary Ann Thompson</a> (CC BY-SA 3.0) and <a href="https://commons.wikimedia.org/wiki/File:Chronic_Lymphocytic_Leukemia.jpg">Ed Uthman</a> (CC BY-SA 2.0), Wikimedia Commons; animated banner CC BY-SA 3.0 (<a href="docs/assets/photos/ATTRIBUTION.md">credits</a>).</sub>
</p>

<p align="center">
  <a href="https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score/actions/workflows/tests.yml"><img src="https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score/actions/workflows/tests.yml/badge.svg" alt="tests"></a>
  <img src="https://img.shields.io/badge/python-3.11%2B-3776AB" alt="Python 3.11+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2ea44f" alt="MIT license"></a>
  <a href="https://osf.io/u5fsh"><img src="https://img.shields.io/badge/pre--registered-OSF%20u5fsh-0d6efd" alt="Pre-registered on OSF"></a>
  <img src="https://img.shields.io/badge/reproducible-make%20all%20%E2%86%92%20make%20check-8250df" alt="Reproducible">
</p>

<img src="docs/assets/logo.svg" align="right" width="270" alt="CLL-TTFT logo">

# CLL-TTFT

**Prognostic value of a gene-expression score for time to first treatment in chronic lymphocytic leukemia: an analysis of four public cohorts.** Manuscript in preparation for *Leukemia & Lymphoma*; preliminary abstract in *American Journal of Hematology* 101(S4), 2026 (LL&M Congress, PO26).

[Model card](docs/MODEL_CARD.md) | [Analysis map](docs/ANALYSIS_MAP.md) | [Manuscript map](docs/MANUSCRIPT_MAP.md) | [Reproduce](#reproduce-everything) | [Cite](CITATION.cff)

***TL;DR:*** *CLL-TTFT is a gene-expression score that ranks untreated CLL patients by how soon they will need treatment. It was built post hoc on four public cohorts (535 patients, 280 treatments; two cohorts on one microarray platform, U133 Plus 2.0, and two RNA-seq cohorts) and tested by holding out each cohort in turn. With each cohort held out from model choice and fitting, C ranges from 0.64 to 0.79 (pooled 0.73, with large between-cohort heterogeneity, I² 76%); in CLL-map it stays prognostic after IGHV status and the genomic risk panel (HR 1.73 per SD). Much of its information is shared with known CLL expression markers (LPL, the published CLL-map expression clusters), and the only fully separate test of the final locked weights is small (31 patients, C 0.645, 0.488–0.802). Every number regenerates with `make all`.*

<p align="center">
  <img src="docs/figures/hero_loco.svg" width="49%" alt="Animation: each cohort is held out in turn and scored by a model trained on the other three">
  <img src="docs/figures/hero_km.svg" width="49%" alt="Animation: treatment-free curves by held-out score tertile in CLL-map">
</p>
<p align="center"><sub><b>Left:</b> leave-one-cohort-out validation, with the real held-out C-index of each cohort (nested procedure). <b>Right:</b> real held-out data, CLL-map patients split into thirds by their held-out score within each cohort (step 13). Both images are generated from <code>results/</code> by <code>pipeline/20_readme_figures.py</code>.</sub></p>

<p align="center">
  <a href="#how-it-works">How it works</a> ·
  <a href="#main-results">Results</a> ·
  <a href="#reproduce-everything">Reproduce</a> ·
  <a href="docs/ANALYSIS_MAP.md">Analysis map</a> ·
  <a href="docs/MANUSCRIPT_MAP.md">Manuscript map</a> ·
  <a href="docs/REVIEWER_ISSUES.md">Reviewer issues</a> ·
  <a href="docs/MODEL_CARD.md">Model card</a> ·
  <a href="data/README.md">Data</a> ·
  <a href="#limitations">Limitations</a> ·
  <a href="CITATION.cff">Cite</a>
</p>

***How does CLL-TTFT work?*** *Each cohort's genes are put on the same scale by z-scoring within that cohort, so microarray and RNA-seq data become comparable. Genes that mainly track non-leukemic blood cells (platelets, myeloid, red and T/NK cells) are removed, so the score reflects the leukemia rather than how much of the sample is leukemia. A ridge Cox model with a separate baseline hazard for each cohort is trained on three cohorts and scores the fourth, rotating through all four; the choice of model settings is also made inside each rotation. The final model (Model 4, 1,000 genes) is refit on all four cohorts and locked with a SHA-256 hash.*

> [!NOTE]
> These are research findings, not a clinical tool. The model was developed after the outcomes of the training cohorts were known (post hoc); see [what is pre-registered](#what-is-pre-registered-and-what-is-not).

### Key findings at a glance

Main model = **Model 4**: multicohort, composition-filtered (genes tied to non-tumor cell content removed).

| | |
|---|---|
| **Cross-cohort accuracy, by cohort** | GSE39671 0.642 · GSE22762 0.768 · CLL-map ICGC 0.713 · CLL-map DFCI 0.792 (nested procedure; each cohort held out from model choice and fitting). Pooled 0.729 (0.668–0.789), I² 76%: performance varies between cohorts |
| **Adds to IGHV + genomics (fully nested)** | Model 4's own recipe, refitted inside each CLL-map training fold with no test-fold outcome anywhere: +0.050 C over IGHV + 12 genomic lesions/mutations + age + sex (+0.033 to +0.069) and +0.025 over that panel plus the CLL-map expression clusters (+0.014 to +0.037) (step 24). A score transported from other cohorts adds less (about +0.01 beyond the clusters, exploratory) |
| **Complements genomics** | the score and the genomic panel each add to the other in a Cox model (likelihood-ratio p = 1 × 10⁻⁶ and 3 × 10⁻⁶) |
| **Independent prognostic factor** | HR 1.73 per SD (1.39–2.16) after adjusting for IGHV and genomics (same with the locked specification: 1.73, 1.42–2.11); 1.61 after also adjusting for cell composition |
| **Within IGHV subgroups (exploratory)** | mutated IGHV C 0.674 (log-rank p = 2 × 10⁻⁸); unmutated IGHV C 0.551 (p = 0.010). Strong IGHV association plus weak discrimination within U-CLL limit the biological interpretation |
| **What the signal is made of** | a broad expression program: random 1,000-gene sets fitted the same way come close (locked Model 4 at the 39th–99th percentile of them across cohorts); a large tumor-burden (cell-composition) component; and an IGHV-linked program (41 of the top 50 genes) that still adds beyond IGHV |
| **Main caveats** | post hoc (outcomes of all training cohorts already seen); no large untouched validation cohort (an attempted independent test, GSE123075, was not feasible with public annotation; section 8c); GSE22762's time origin and pre-treatment status are not stated by its source (results without it are similar; section 8c); a model trained on microarrays alone transfers poorly to RNA-seq (C 0.59); only modestly better than the single gene LPL (section 8b); specific genes matter little beyond a broad program; 1,000 genes; scoring needs a batch of samples; absolute risk not calibrated |

### Three different evaluations of Model 4 — do not mix them up

| Evaluation | What was held out | Result | Caveat |
|---|---|---|---|
| **1. Nested procedure** (step 11) | each cohort, from configuration choice and fitting | C 0.642 / 0.768 / 0.713 / 0.792 (GSE39671 / GSE22762 / ICGC / DFCI) | the chosen configuration differs between folds, so this evaluates the *method*, not the final weights |
| **2. Locked specification refit** (step 19 E) | each cohort, from fitting only | C 0.642 / 0.802 / 0.726 / 0.790 | the configuration (top 1,000 genes, penalty 1) was chosen with outcomes of all four cohorts: optimistic |
| **3. Final locked weights** (step 08) | 31 GSE22762 U133A/B patients never used for Models 3–4 | C 0.645 (0.488–0.802) | small; same study as GSE22762; these outcomes had already been analysed for Models 1–2; the GSE22762 time origin is unverified (section 8c) |

Model 4 was developed post hoc (Dec 4, 2026). The OSF registrations (u5fsh, vepmd) cover Models 1–2 only; the plan for a prospective test of Model 4 (`prereg/ADDENDUM3_DRAFT.md`) and the GSE123075 plan (`prereg/ADDENDUM4_GSE123075_PLAN.md`) are not registered.

## How it works

```mermaid
flowchart LR
    subgraph IN["Four TTFT cohorts"]
        A["GSE39671<br/>U133 Plus 2 · >90% CLL cells<br/>130 pts / 67 events"]
        B["GSE22762<br/>U133 Plus 2 · PBMC<br/>70 / 35"]
        C["CLL-map ICGC<br/>RNA-seq<br/>240 / 131"]
        D["CLL-map DFCI<br/>RNA-seq<br/>95 / 47"]
    end
    IN --> H["Harmonise<br/>shared genes (10,668)<br/>z-score within cohort"]
    H --> F["Remove 378<br/>cell-composition genes"]
    F --> L["Nested leave-one-cohort-out<br/>16 fixed model configurations<br/>config chosen on training cohorts only"]
    L --> V["Held-out C per cohort<br/>(honest estimate)"]
    L --> M4["Model 4 (main, locked)<br/>1,000 genes · stratified ridge Cox<br/>fit on all 535 patients"]
    C & D --> G["IGHV + genomics<br/>(CLL-map)"]
    V --> R["Beyond IGHV + genomics?<br/>within-IGHV · multivariable Cox<br/>td-AUC · KM"]
    G --> R
```

1. **Harmonise.** Gene symbols are intersected across platforms. Each gene is z-scored *within* each cohort, which removes platform and batch differences in level and scale.
2. **Choose and validate honestly.** Each cohort is held out in turn. The remaining cohorts choose among 16 pre-fixed configurations (gene ranking × penalty) by their own leave-one-cohort-out C, and the chosen model scores the held-out cohort once. A cohort's outcomes never touch its own model.
3. **Remove composition.** 378 genes tied to platelet, myeloid, red-cell or T/NK content are dropped. They are defined from expression alone (no outcomes), using all four cohorts (step 15); choosing them from the training cohorts only inside each fold gives the same accuracy (step 21). The whole procedure is repeated on the remaining 10,290 genes.
4. **Lock.** The final model (Model 4, 1,000 genes) is refitted on all four cohorts with a stratified ridge Cox model (a separate baseline hazard per cohort) and hashed. Model 3 (all genes) is kept as a comparator.
5. **Test added value.** In CLL-map the score is compared with, and combined with, IGHV, FISH lesions and driver mutations.

## Cohorts

Five time-to-first-treatment cohorts (Table 1; step 09). Time runs from the sample date in GSE39671 and CLL-map (stated by the sources). For GSE22762 the source does not state the time origin or whether patients were untreated when sampled; the analysis assumes time from sampling (checks and a stress test without GSE22762: section 8c). Follow-up is the reverse Kaplan-Meier median. Table 1 lists each cohort's time origin, event and censoring definitions, and treatment status at sampling.

| Cohort | Platform · sample | n | Events | Median TTFT (y) | Median follow-up (y) | Use |
|---|---|---|---|---|---|---|
| GSE39671 | U133 Plus 2 · >90% CLL cells | 130 | 67 | 4.91 | 4.88 | training / held-out |
| GSE22762 | U133 Plus 2 · PBMC | 70 | 35 | 2.25 | 3.14 | training / held-out |
| CLL-map ICGC | RNA-seq · CLL cells | 240 | 131 | 3.74 | 7.19 | training / held-out |
| CLL-map DFCI | RNA-seq · CLL cells | 95 | 47 | 10.74 | 9.88 | training / held-out |
| GSE22762 U133A+B | U133A + B · PBMC | 31 | 21 | 1.56 | 2.95 | untouched by Models 3–4 |

Age, sex, IGHV status and genomic lesions are recorded only in CLL-map (IGHV unmutated: ICGC 36.1%, DFCI 31.6%); the GEO cohorts have none of them. Full table: [`results/09_cohort_characteristics/`](results/09_cohort_characteristics).

## Main results

All numbers are produced by `make all` and stored in [`results/`](results); each one maps to a pipeline step in the [analysis map](docs/ANALYSIS_MAP.md).

### 1. Accuracy in cohorts the model never saw

| Held-out cohort | n / events | **Model 4 procedure** (nested) | Model 4 locked specification | Model 3 procedure (all genes) | Model 1 (locked 30-gene) |
|---|---|---|---|---|---|
| GSE22762 · microarray · PBMC | 70 / 35 | **0.768** (0.694–0.843) | 0.802 (0.748–0.858) | 0.805 (0.742–0.865) | 0.720 (0.620–0.814) |
| CLL-map ICGC · RNA-seq | 240 / 131 | **0.713** (0.671–0.756) | 0.726 (0.685–0.767) | 0.699 (0.655–0.746) | 0.602 (0.543–0.656) |
| CLL-map DFCI · RNA-seq | 95 / 47 | **0.792** (0.731–0.849) | 0.790 (0.715–0.853) | 0.781 (0.711–0.842) | 0.688 (0.608–0.764) |
| GSE39671 · microarray | 130 / 67 | **0.642** (0.574–0.706) | 0.642 (0.574–0.706) | 0.652 (0.585–0.713) | development cohort |

Harrell's C, 95% bootstrap CI. These intervals resample patients with the fitted scores held fixed (they condition on the fitted model), so they leave out model-selection and fitting uncertainty and are narrower than the uncertainty for a new cohort. **The cohort-level estimates are the primary result;** the pooled random-effects estimate is 0.729 (0.668–0.789) with I² 76% and a 95% prediction interval for a new cohort of about 0.46–0.99 (section 8).

- **Procedure (nested):** for each held-out cohort, the other three choose one of 16 fixed configurations and fit it; the held-out cohort is scored once. This is the honest estimate of the *method*. The configuration chosen was not always Model 4's: uni_1000_p1 (GSE39671), all_2000_p10 (GSE22762), pca_10_p0.1 (ICGC), all_2000_p10 (DFCI).
- **Locked specification:** Model 4's own configuration (top 1,000 genes by univariate screen, ridge penalty 1) refit on the other three cohorts (step 19). This describes the published model, but it is slightly optimistic because that configuration was chosen with all four cohorts (mean C 0.740 vs 0.729 for the procedure).
- Downstream analyses in sections 2–5 use the procedure's held-out scores; step 19 repeats the key ones with the locked specification (section 6).

<img src="docs/figures/fig1_heldout_discrimination.png" width="700" alt="Held-out C by cohort for Models 4, 3 and 1">

### 2. Added value beyond IGHV, genomics and the CLL-map expression clusters

**Fully nested (step 24; replaces the non-nested step 22 comparison).** CLL-map, n = 335, 10 × 5-fold CV stratified by cohort × event. Inside each training fold, Model 4's own recipe (composition-filtered genes, top 1,000 by univariate screen, stratified ridge Cox, penalty 1) is refitted on the training CLL-map patients plus the two microarray cohorts; the clinical layer is trained on out-of-fold expression scores (inner 5-fold), and the test fold is scored once. No test-fold outcome reaches any part of the model. "Genomics" = IGHV + TP53, ATM, trisomy 12, del13q, NOTCH1, SF3B1, BIRC3, EGR2, XPO1, NFKBIE, POT1, MYD88 + age + sex; "clusters" = the 8 published CLL-map expression clusters (Knisbacher 2022). Cohort-stratified C, mean of 10 repeats; 95% CI by resampling patients within cohort (2,000 draws):

| Comparator | C | + nested expression score | ΔC (95% CI) |
|---|---|---|---|
| IGHV | 0.678 | 0.779 | +0.101 (+0.078 to +0.124) |
| IGHV + clusters | 0.734 | 0.780 | +0.046 (+0.030 to +0.062) |
| IGHV + genomics | 0.723 | 0.773 | +0.050 (+0.033 to +0.069) |
| IGHV + genomics + clusters | 0.751 | 0.777 | +0.025 (+0.014 to +0.037) |
| Expression score alone | 0.785 | — | vs IGHV + clusters +0.051 (+0.025 to +0.076) |

The gain was positive in all 10 repeats for every comparator. Two qualifications: (1) the configuration (top 1,000 genes, penalty 1) was chosen in step 14 with all cohorts' outcomes, so the gene screen and weights are nested but that choice is not; (2) this score is trained partly on patients from the same CLL-map cohort, which is easier than transporting a score from other cohorts. The score transported from other cohorts (held-out leave-one-cohort-out score, step 22) adds only about +0.010 beyond IGHV + clusters, and that comparison is exploratory because those scores were generated before the CV splits. A score trained on the two microarray cohorts alone (no CLL-map outcomes at all) reaches C 0.589 in CLL-map and adds nothing to the clinical models (ΔC −0.004 to +0.006).

**Separate 200-gene score (step 12).** The figure and the bullets below come from an earlier, separate 200-gene composition-filtered score fitted inside each CLL-map training fold (step 12), not Model 4:

<img src="docs/figures/fig2_cllmap_benchmark.png" width="680" alt="CLL-map benchmark">

- **Gain over IGHV + genomics, 200-gene score** (bootstrap 95% CI, step 16): expression score alone +0.049 (+0.022 to +0.081); expression added to IGHV + genomics +0.041 (+0.025 to +0.058); gain over IGHV alone +0.095 (+0.067 to +0.124). A stacked combination of expression and genomics did not beat expression alone (−0.009, −0.024 to +0.006), but in a Cox model the genomic panel still adds to the held-out score (likelihood-ratio p = 3 × 10⁻⁶, step 19), so genomics is not absorbed.
- In patients the model never saw, the held-out Model 4 score stays prognostic after adjusting for IGHV, TP53, ATM, trisomy 12, del13q, NOTCH1, SF3B1, age and sex: **HR 1.73 per SD (1.39–2.16), p = 1.3 × 10⁻⁶**. Adding time from diagnosis to sampling leaves it unchanged.
- Time-dependent AUC (pooled CLL-map): **0.81 at 2 years, 0.84 at 5 years.**
- **Within IGHV subgroups (exploratory; report both together).** Mutated IGHV: C 0.674 (cohort-stratified 0.667; locked specification 0.669), log-rank p = 2 × 10⁻⁸ across score tertiles. Unmutated IGHV: C 0.551 (stratified 0.542; locked specification 0.606), log-rank p = 0.010 (97 of 116 patients were treated). The score is strongly IGHV-associated, so these subgroup results narrow, rather than establish, its biological interpretation.

<img src="results/13_robustness_composition_free/km_within_ighv.png" width="680" alt="Kaplan-Meier by Model 4 score tertile within M-CLL and U-CLL">

### 3. Calibration and time-dependent AUC in each held-out cohort

Step 17, held-out Model 4 procedure scores:

| Held-out cohort | Calibration slope (95% CI) | td-AUC 1 y | 2 y | 3 y | 5 y |
|---|---|---|---|---|---|
| GSE22762 | 1.95 (1.46–2.80) | 0.81 | 0.85 | 0.86 | n/a* |
| CLL-map ICGC | 1.36 (1.06–1.76) | 0.75 | 0.80 | 0.84 | 0.82 |
| CLL-map DFCI | 1.46 (1.14–2.13) | 0.84 | 0.85 | 0.88 | 0.92 |
| GSE39671 | **0.32 (0.16–0.51)** | 0.71 | 0.68 | 0.68 | 0.69 |

The score is meant to rank patients; the slope checks the scale of its linear predictor, not absolute risk. Absolute treatment probabilities were not established. A slope of 1 means held-out risk differences are correctly scaled. Above 1, predictions are too cautious (true differences are larger): GSE22762, ICGC, DFCI. Below 1, they are too extreme: GSE39671. Model 3's slopes were 1.16 / 1.24 / 0.98 / 0.32 (`results/17_heldout_calibration_tdauc/`). \*Fewer than 10 patients untreated beyond 5 years. Kaplan-Meier curves by tertile in every cohort: `results/17_heldout_calibration_tdauc_composition_free/km_heldout_by_cohort.png` (in GSE22762 the intermediate tertile drops to 0 at 5.45 y because that event is the last patient still under follow-up).

### 4. What the score is made of: cell composition

Step 15. Marker sets and the decision rule were written into the step 15 script before it was run (no separate time stamp). Platelet, myeloid and T/NK content predict *later* treatment on their own, consistent with a smaller leukemic fraction (lower tumor burden). This section analyses the all-gene **Model 3** score. By the pre-specified rule, composition is a **major component** of it: removing composition from the held-out score lowers C by 0.026–0.098. However:
- after adjustment the score remains prognostic in GSE22762 (HR 2.73 per SD), ICGC (2.13) and DFCI (2.59), all p ≤ 5 × 10⁻⁶, but not in GSE39671, whose samples were >90% CLL cells (1.18, p = 0.26);
- a model rebuilt without any of the 378 composition-linked genes keeps held-out C 0.642 / 0.768 / 0.713 / 0.792 (GSE39671 / GSE22762 / ICGC / DFCI);
- in CLL-map the score's HR is unchanged by adding composition to IGHV + genomics (1.49, p = 0.0016), and the composition-filtered score is stronger (1.61, p = 7 × 10⁻⁵).

This is why the composition-filtered model became the main model (decided after step 15; see [What is pre-registered](#what-is-pre-registered-and-what-is-not)).

### 5. Head-to-head with published CLL signatures

Step 18. Published signatures are scored without refitting on any test cohort. † = the signature used this cohort for training or validation, so the test is not independent.

| Harrell's C | GSE22762 | CLL-map ICGC | CLL-map DFCI | CLL-map: HR per SD adj. IGHV + genomics | CLL-map: C within M-CLL |
|---|---|---|---|---|---|
| **Model 4 (held-out procedure)** | 0.768 | **0.713** | **0.792** | **1.73** (p 1×10⁻⁶) | **0.674** |
| Herold PS.8 (2011) | 0.773 † | 0.672 | 0.739 | 1.32 (p 0.008) | 0.607 |
| CLL15 gene set (2022)* | 0.813 | 0.697 | 0.689 | 1.51 (p 5×10⁻⁶) | 0.659 |
| Mosquera 290 genes (2019)* | 0.769 | 0.641 † | 0.660 | 1.32 (p 0.001) | 0.644 |
| CD6 (2025) | 0.592 | 0.557 † | 0.655 | 1.02 (p 0.85) | 0.580 |
| Bou Samra 20-gene (2014) | 0.745 † | 0.474 | 0.596 | 0.92 (p 0.29) | 0.485 |
| Model 1 (locked, ours) | 0.722 | 0.602 | 0.688 | 1.17 (p 0.09) | 0.590 |

\*No weights are published for CLL15 (15 genes) or Mosquera (290 genes, used for clustering), so both gene sets were refit on GSE39671: reconstructions, not the original assays. Gene lists, weights and sources: [`config/published_signatures.json`](config/published_signatures.json).

Herold PS.8 and the CLL15 genes beat random sets of high-variance genes in CLL-map (92nd–100th percentile). The myeloid-heavy Bou Samra signature does not transfer from PBMC arrays to tumor-enriched RNA-seq, consistent with the composition finding in section 4.

### 6. Checks on Model 4 (step 19, post hoc)

**Composition cut-off.** The gene filter uses |r| ≥ 0.4 with the non-tumor cell scores. Rerunning the whole nested procedure with other cut-offs barely changes held-out accuracy (nested procedure C):

| Cut-off \|r\| | Genes removed | GSE39671 | GSE22762 | CLL-map ICGC | CLL-map DFCI | Mean |
|---|---|---|---|---|---|---|
| 0.3 | 660 | 0.628 | 0.760 | 0.714 | 0.786 | 0.722 |
| 0.4 | 378 | 0.642 | 0.768 | 0.713 | 0.792 | 0.729 |
| 0.5 | 250 | 0.643 | 0.805 | 0.709 | 0.787 | 0.736 |

**Proportional hazards.** Schoenfeld tests show no departure for the held-out score in CLL-map (p = 0.81 alone; p = 0.82 with IGHV, genomics, age and sex; no covariate below p 0.13). Per cohort, the only nominal departure is GSE22762 (p = 0.042, n 70).

**Model 4 procedure vs Model 1 on the same patients** (paired bootstrap, 2,000 resamples; Model 1 was trained on GSE39671, so that cohort is excluded): GSE22762 +0.046 (−0.039 to +0.140), CLL-map ICGC +0.111 (+0.058 to +0.172), CLL-map DFCI +0.104 (+0.022 to +0.186); pooled across the three +0.106 (+0.062 to +0.158). In the small untouched U133A/B set, Model 4 is not better (section 9).

**Locked specification** (Model 4's own configuration refit without each cohort): held-out C 0.642 / 0.802 / 0.726 / 0.790 (GSE39671 / GSE22762 / ICGC / DFCI). In CLL-map: adjusted HR 1.73 per SD (1.42–2.11); within mutated IGHV C 0.669, within unmutated 0.606 (cohort-stratified). Versus Model 1 on the same patients: pooled +0.119 (+0.077 to +0.166).

**Random-gene null.** 1,000 random sets of 1,000 composition-filtered genes, each fitted the same way (ridge Cox, cohort strata) on three cohorts and scored on the fourth:

| Held-out cohort | Locked specification | Random sets: mean | 95th percentile | Locked spec. percentile |
|---|---|---|---|---|
| GSE39671 | 0.642 | 0.625 | 0.646 | 90.6 |
| GSE22762 | 0.802 | 0.743 | 0.783 | 99.2 |
| CLL-map ICGC | 0.726 | 0.730 | 0.751 | 38.6 |
| CLL-map DFCI | 0.790 | 0.774 | 0.796 | 86.4 |

Random gene sets do almost as well. The supervised choice of genes helps clearly only in GSE22762, and not at all in ICGC. As with Model 1 (WP1), the signal is a broad expression program, not a specific gene list. The claim is accuracy of a multicohort expression score, not a new set of genes.

**What the genes are.** 41 of the 50 highest-weight genes differ between mutated and unmutated IGHV in CLL-map (Mann-Whitney, BH q < 0.05), so much of the score is an IGHV-linked expression program, although it still adds beyond IGHV (sections 2 and 5). Known IGHV-surrogate genes rank as follows among the 1,000: NRIP1 34, TLE1 203, CRY1 415, ZAP70 840. LPL, ADAM29, CLLU1 and SEPT10 are not measured in all four cohorts, so they cannot enter the model. The top 100 genes carry 27% of the total weight. Ridge weights on 1,000 correlated genes cannot be read one gene at a time (ZAP70, for example, has a small negative weight). Full ranked list: [`results/19_model4_checks/model4_genes_ranked.csv`](results/19_model4_checks/model4_genes_ranked.csv).

### 7. Further checks on Model 4 (step 21, post hoc)

**Composition filter chosen from training cohorts only.** In the main analysis the composition-linked genes are chosen from the expression of all four cohorts (no outcomes), so a held-out cohort's expression helps decide which genes are removed (transductive preprocessing). Choosing them inside each fold from the three training cohorts only gives the same accuracy:

| Held-out cohort | Genes removed (training only) | Procedure C | (all-cohort filter) | Locked specification C | (all-cohort filter) |
|---|---|---|---|---|---|
| GSE39671 | 438 | 0.638 | 0.642 | 0.638 | 0.642 |
| GSE22762 | 331 | 0.805 | 0.768 | 0.805 | 0.802 |
| CLL-map ICGC | 496 | 0.716 | 0.713 | 0.724 | 0.726 |
| CLL-map DFCI | 329 | 0.785 | 0.792 | 0.790 | 0.790 |

Mean C: procedure 0.736 (all-cohort filter 0.729); locked specification 0.739 (0.740). With this filter, the held-out cohort's expression is used only for its own within-cohort scaling and for the list of genes measured on every platform.

**Scoring one patient at a time.** Each held-out patient was standardised with the mean and SD of a different cohort on the same platform, so no patient needed its own batch:

| Held-out cohort | Reference cohort | C, within-batch | C, fixed reference | Spearman ρ of scores | Mean score shift (SD) |
|---|---|---|---|---|---|
| GSE39671 | GSE22762 | 0.642 | 0.649 | 0.984 | +0.37 |
| GSE22762 | GSE39671 | 0.802 | 0.801 | 0.875 | -2.76 |
| CLL-map ICGC | CLL-map DFCI | 0.726 | 0.722 | 0.993 | +0.24 |
| CLL-map DFCI | CLL-map ICGC | 0.790 | 0.792 | 0.994 | +0.06 |

Ranking (and so C) is preserved. The absolute level shifts when the reference differs in sample type (GSE22762 is PBMC; GSE39671 is >90% CLL cells: shift -2.76 SD), so a clinical version would need a fixed reference of the same sample type and platform.

**Partial CLL-IPI.** β2-microglobulin is not recorded in the public CLL-map data and Rai stage is recorded for only 21 of the 335 patients, so the full CLL-IPI (and IPS-E, which also needs lymphocyte count and palpable nodes) cannot be computed. Using the available CLL-IPI factors with their published points (TP53 aberration 4, unmutated IGHV 2, age > 65 years 1; n 333, 176 events): cohort-stratified C 0.658 for the partial CLL-IPI vs 0.734 for the held-out score (locked specification); adjusted for the partial CLL-IPI, HR 2.13 per SD (1.81–2.52), p = 5 × 10<sup>-19</sup>. Superiority over the complete CLL-IPI or IPS-E is not tested.

### 8. Second round of reviewer checks (step 22, post hoc)

**Beyond the published CLL-map expression clusters.** CLL-map's own unsupervised expression clusters (Knisbacher 2022) already predict TTFT independently of IGHV in the same RNA-seq data. In CLL-map (held-out Model 4 score, cohort-stratified Cox):

| Adjusted for | n / events | HR per SD, procedure | HR per SD, locked specification |
|---|---|---|---|
| IGHV + expression cluster | 333 / 176 | 1.44 (1.13–1.83), LR p 0.003 | 1.55 (1.26–1.91), LR p 5 × 10<sup>-5</sup> |
| IGHV + 12 lesions/mutations + age + sex + cluster | 333 / 176 | 1.39 (1.04–1.84), LR p 0.024 | 1.49 (1.17–1.89), LR p 0.001 |
| IGHV + genomics + age + sex + epitype + epiCMIT | 291 / 156 | 1.39 (1.05–1.84), LR p 0.021 | 1.39 (1.09–1.77), LR p 0.009 |
| all of the above + cluster + IGLV3-21 R110 (~6 events per variable) | 291 / 156 | 1.20 (0.87–1.66), LR p 0.27 | 1.32 (1.01–1.72), LR p 0.04 |

The held-out (transported) score stays statistically independent of the clusters, but adds little discrimination beyond them in an exploratory CV comparison: IGHV + cluster 0.733 → + score 0.743 (ΔC +0.010, −0.003 to +0.023); IGHV + genomics + cluster 0.748 → + score 0.752 (+0.004, −0.005 to +0.012). **Exploratory:** these held-out scores were generated before the CV splits, and an ICGC patient's score came from a model trained with DFCI outcomes (and vice versa), so test-fold outcomes could inform training-fold scores. The fully nested comparison is in section 2 (step 24). The clusters still add given genomics and the score (LR p 0.033). **In CLL-map the score largely recaptures the prognostic information of the published transcriptional subtypes**; what it adds is a model trained mainly on other cohorts that also works on microarrays. Against the full set of published molecular markers its independent effect is attenuated and borderline.

**Competing risk.** 27 of the 157 censored CLL-map patients died without treatment. Fine-Gray subdistribution HR for treatment, adjusted for IGHV + genomics + age + sex: 1.67 (1.08–2.59); composite treatment-or-death: HR 1.68 (1.36–2.09). Five-year cumulative incidence of treatment by held-out tertile (Aalen-Johansen): 17% / 45% / 82% (1 − Kaplan-Meier: 17% / 46% / 86%). The score is not associated with dying untreated after IGHV, age and sex (HR 1.46, 0.83–2.58).

**Between-cohort heterogeneity.** Random-effects pooled held-out C: procedure 0.729 (0.668–0.789), I² 76%; locked specification 0.741 (0.676–0.805), I² 81%. With four cohorts the 95% prediction interval for a new cohort is very wide (about 0.45–0.99).

**Patient overlap.** GSE22762's GPL570 (107 patients) and U133A/B (44 patients) series share no patient codes, so the untouched U133A/B test uses different patients.

### 8b. Technical QC and sensitivity (step 23, post hoc)

**Single known genes.** With fixed literature directions and no fitting, the best single comparator is LPL (C 0.627 / 0.712 / 0.666 / 0.775 in GSE39671 / GSE22762 / ICGC / DFCI). Model 4 is better pooled across cohorts (ΔC +0.038, 0.011 to 0.069) but the per-cohort differences are significant only in ICGC (+0.047, 0.009 to 0.088). ZAP70, CD38, CLLU1, ADAM29 and LPL + ZAP70 are weaker than LPL.

**Censoring-robust C.** Uno's IPCW C at 5 years (procedure): GSE39671 0.645, GSE22762 0.790, ICGC 0.712, DFCI 0.819 — the same picture as Harrell's C.

**Sample QC.** Recorded sex agrees with XIST / Y-gene expression in 333 of 335 CLL-map patients; dropping the 2 mismatches leaves the adjusted HR unchanged (1.72 vs 1.74 per SD). No duplicate profiles (no pair with r > 0.9) within any cohort or between GSE39671 and GSE22762.

**Other.** Complete-case analysis (IGHV and genomics missing for 2 of 335 patients). Over 20 different CV seed sets, the transported score's ΔC beyond IGHV + expression clusters is 0.013 to 0.017 (exploratory: more seeds do not remove step 22's dependency; see step 24).

### 8c. GSE22762 time origin and the attempted independent test (steps 25–26, post hoc)

**What is known.** GEO gives GSE22762's outcome as "time to treatment (days)" and "overall survival (days)" without a time origin, and does not say whether patients were untreated when sampled. The source letter (Herold et al., *Leukemia* 2011; doi 10.1038/leu.2011.125) and its Supplementary Methods could not be read. A later paper describes the same array cohort as unsorted samples from treatment-naive (83%) and pretreated (17%) patients (Haematologica 2021; doi 10.3324/haematol.2020.251561), so some GSE22762 patients may have been treated before sampling, and for them "time to treatment" may mean time to *next* treatment. 37 of the 107 GPL570 patients have no time to treatment in GEO and were never used.

**Internal checks (step 25 A; consistent with a sampling origin, not proof).** Time to treatment never exceeds overall survival (0 of 101). Follow-up of living patients is much longer on the older platform (U133A/B median 6.59 y, minimum 3.87 y) than on U133 Plus 2.0 (median 3.73 y; Mann-Whitney p = 2 × 10<sup>-13</sup>), as expected if time runs from the sample date to one data cut-off; a diagnosis origin would not shift follow-up by platform. Whatever the origin, every patient's interval from origin to last contact is at most 6.1 years.

**Stress test without GSE22762 (step 25 B–F).** GSE22762 removed from training and testing (three cohorts; same genes, configurations and rules):

| Held-out cohort | Nested procedure C (95% CI) | (with GSE22762 in training) | Locked specification C | (with GSE22762) |
|---|---|---|---|---|
| GSE39671 | 0.610 (0.532–0.684) | 0.642 | 0.625 | 0.642 |
| CLL-map ICGC | 0.723 (0.678–0.765) | 0.713 | 0.728 | 0.726 |
| CLL-map DFCI | 0.786 (0.718–0.847) | 0.792 | 0.780 | 0.790 |

Pooled over the same three cohorts (random effects): 0.709 (0.623–0.794) without GSE22762 vs 0.717 with it in training. In CLL-map the score trained without GSE22762 stays prognostic after IGHV + genomics + age + sex (HR 1.82 per SD, 1.41–2.36; locked specification 1.66, 1.35–2.05) and after IGHV + clusters (1.48; 1.57). The headline conclusions do not depend on GSE22762. The same-study U133A/B test does: the specification refitted on the three cohorts reaches only C 0.590 (0.426–0.745) on the 31 U133A/B patients vs 0.645 for Model 4 (difference −0.055, −0.166 to +0.045), so the U133A/B result should be qualified as same-study and dependent on GSE22762-trained information.

**Attempted independent test: GSE123075 (step 26).** GSE123075 (63 patients with Rai 0/I, unmutated-IGHV CLL sampled within 2 months of diagnosis; treated within 2 years vs untreated for 5 or more years) is the only further public GEO series found with a treatment-timing outcome. An analysis plan was written and committed before any outcome-linked analysis (`prereg/ADDENDUM4_GSE123075_PLAN.md`, commit f2a4b94). Its pre-specified annotation gate failed: the platform (GPL21827, Arraystar Human LncRNA v4) has no gene symbols on GEO, and the submitter's supplementary annotation covers only 1,330 differentially expressed non-coding probes (2.8% of probes; an outcome-selected list). As the plan requires, no score was computed. It can be run, under an amended plan, once the full GPL21827 probe annotation is obtained from the manufacturer.

### 9. Pre-registered findings for the first-generation models (OSF u5fsh / vepmd)

- **WP1, WP4, WP2b (Models 1–2):** the locked 30-gene model beats random genome-wide 30-gene sets (p = 0.005) but not random sets drawn from the 100 most variable genes (p = 0.55). The prognostic signal belongs to a broad, high-variance expression program rather than to the specific genes. External calibration slope 2.58 (predictions too compressed, no overfitting). td-AUC 0.78 / 0.77 / 0.79 at 1 / 2 / 3 years. Model 2 is not better than Model 1 in CLL-map (+0.011, −0.006 to +0.029).

- **WP2a (31 U133A/B patients, 21 events):** Model 1 C 0.686 (0.526–0.825), Model 2 0.715 (0.551–0.861). These patients were never used to build Models 3–4, so they are an untouched test for them too: Model 4 C 0.645 (0.488–0.802), Model 3 0.674. The cohort is small, so intervals are wide; Model 4 is not better than Model 1 here (−0.041, −0.201 to +0.104).
- **WP3 (IGHV):** Models 1–2 are only weakly to partly IGHV-linked (AUC 0.59–0.75 for unmutated vs mutated IGHV across GSE28654, GSE51529, GSE9992 and CLL-map) and add a little beyond IGHV in CLL-map (+0.03 C; not significant once age is added). Model 4 (post hoc) largely tracks IGHV (AUC 0.92–0.95 in the three independent GEO cohorts, 0.90 held-out in CLL-map) **and** adds beyond it (HR 1.84 per SD, +0.059 C, 95% CI +0.033 to +0.086). IGHV-surrogate genes in Model 1: LPL, CRY1, NRIP1, LDOC1, TOX2, ZNF804A.
- **WP5 (fully nested selection):** C 0.664 ± 0.063 in GSE39671 (10 × 5-fold), in line with the earlier 0.662 ± 0.040.
- **WP6 (published comparator):** Herold PS.8 in GSE39671: C 0.657 (step 18).

## Repository layout

```
├── pipeline/                numbered analysis steps (run in order; each writes results/<step>/)
│   ├── 00_verify_inputs.py              SHA-256 check of every input
│   ├── 01–08_*.py                       pre-registered analyses, Models 1–2   (OSF u5fsh, vepmd): WP0–WP5
│   ├── 09_cohort_characteristics.py     Table 1 (descriptive)
│   ├── 10–26_*.py                       multicohort Models 3–4, added value, cell composition, calibration, published signatures, Model 4 and reviewer checks, referee answers (post hoc, Dec 2026)
│   │                                    (steps 11–14, 16, 17 run twice: default = Model 3, --variant composition_free = Model 4)
│   └── 20_readme_figures.py             figures in this README
├── src/cllttft/             shared package: data loaders, Cox fitter, metrics, locked-model scoring
├── models/                  locked models (never edited; SHA256SUMS in each folder)
│   ├── model1_locked/  model2_locked/  model3_locked/  model4_locked/ (main)
├── results/                 every number and figure, one folder per pipeline step
├── prereg/                  pre-registration and addenda (as registered on OSF)
├── config/                  data_manifest.tsv (inputs, sources, SHA-256) · published_signatures.json (benchmark gene lists)
├── data/README.md           how to obtain the inputs (patient-level data are not in the repository)
├── docs/                    analysis map, model card, figures, assets (banner)
├── tests/                   pytest suite (locked hashes, Cox fitter, sanity gates)
├── tools/                   check_reproduction.py (used by make check) · make_photo_banner.py (README banner) · make_logo.py (logo)
├── legacy/june2026_pipeline original June–September 2026 pipeline (kept unchanged for the AJH abstract)
├── legacy/dec2026_model2_development_logs  console logs of the registered Model 2 runs (archival)
├── Makefile  pyproject.toml  requirements.txt  CITATION.cff  CHANGELOG.md  LICENSE
```

## Installation

Python ≥ 3.11 (results were produced with 3.13.18 on Linux x86-64). Runs on a laptop CPU; no GPU needed.

```bash
git clone https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score.git
cd CLL-TTFT-Multicohort-Transcriptomic-Score
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
make install          # = pip install -r requirements.txt && pip install -e . --no-deps
make test             # runs without patient data (data-dependent tests are skipped)
```

## Data

All cohorts are public. The patient-level files are **not** redistributed here. [`data/README.md`](data/README.md) explains where each file comes from, and [`config/data_manifest.tsv`](config/data_manifest.tsv) lists its SHA-256. Put the files in `data/raw/` (or set `CLL_DATA=/path/to/folder`), then run `make verify`.

## Reproduce everything

```bash
make all      # ~75 min on 2 CPU cores: verify → steps 10–26 (10–17 for both variants) → steps 01–09 → figures
make check    # tests + confirms every result is byte-identical and every figure pixel-identical to the committed versions
make check-numeric   # on any other machine: every number must agree to 1e-8 (last-digit round-off allowed), figures pixel-identical
```

Byte-identical results are expected only on the original environment (Python 3.13.18, Linux x86-64, pinned packages). On another machine the maths library can round the last printed digit differently; `make check-numeric` is the check to use there. A clean rebuild on a second machine (Dec 5, 2026: results deleted, `make all`) matched every number (largest absolute difference 1 × 10<sup>-9</sup>), every figure pixel for pixel, and all four locked models exactly.

Every step is deterministic (fixed seeds, no timestamps in outputs, matplotlib defaults pinned). Steps 02 and 14 regenerate the Model 2, 3 and 4 locks and assert that they equal the stored locked files. See [`docs/ANALYSIS_MAP.md`](docs/ANALYSIS_MAP.md) for what each step does, its inputs and outputs, and its status.

## Score a new cohort

```python
import pandas as pd
from cllttft.models import model4, score

X = pd.read_csv("my_cohort_log2_expression.csv", index_col=0)   # patients × gene symbols, log2 scale
risk, n_measured = score(X, model4(), mode="within")           # higher = earlier treatment
```

Genes are z-scored within the cohort you supply, so score a batch of patients and report how many of the 1,000 genes were measured. Single patients can be ranked against a fixed reference cohort of the same platform and sample type (section 7), but absolute risk is not calibrated.

## What is pre-registered and what is not

| Label | Analyses |
|---|---|
| **Registered** (OSF u5fsh, Dec 2, 2026; Addendum 1 vepmd) | Steps 01–08 (09 = descriptive Table 1): Model 1 sanity gate, Model 2 development and lock, random-signature null (WP1), calibration and td-AUC (WP4), CLL-map validation (WP2b), IGHV dependence (WP3, all four cohorts), fully nested ranking (WP5), U133A/B validation (WP2a); WP6 inside step 18. All registered analyses are complete |
| **Post hoc** (Dec 4–6, 2026; outcomes of all cohorts already seen) | Steps 10–26 (24 = fully nested added value; 25 = GSE22762 time-origin checks and stress test; 26 = feasibility gate of the GSE123075 independent test, planned in advance in `prereg/ADDENDUM4_GSE123075_PLAN.md`, not registered; 18 = published-signature benchmark; 19 = cut-off sensitivity, proportional hazards, paired comparison with Model 1, gene biology, random-gene null; 21 = training-only composition filter, single-patient scoring, partial CLL-IPI; 22 = expression clusters, epigenetic markers, competing risk, random-effects pooling, GSE22762 patient overlap; 23 = single-gene comparators, Uno's C, sample QC, seed stability): clinical/genomic benchmark, multicohort Models 3 and 4, integration with IGHV + genomics, robustness, cell composition, bootstrap of added value, held-out calibration. Choosing Model 4 as the main model was decided after the step 15 results were seen |

Steps 03–05 and 08 were rebuilt on Dec 4, 2026 because the Dec 2 scripts were not committed. Steps 03–05 reproduce the recorded results exactly, apart from bootstrap intervals in step 05 (differences ≤ 0.004). For step 08 the probe-mapping rule (pooled U133A+B probes, all gene symbols) was chosen because it reproduced the recorded Model 1 C, so that preprocessing choice was matched to an outcome result; the outcomes of these 31 patients had been analysed for Models 1–2 on Dec 2, but Model 4 was locked before it was scored on them. See [`docs/ANALYSIS_MAP.md`](docs/ANALYSIS_MAP.md).

## Limitations

These are the points a reviewer will raise, and how far the repository answers each.

1. **Post hoc development.** Models 3 and 4 were built after the outcomes of all four training cohorts had been examined, and Model 4 was chosen as the main model after the composition analysis (step 15). Nested leave-one-cohort-out validation keeps each cohort's outcomes out of its own model, but it cannot remove study-level choices made after seeing earlier results. A truly prospective test needs a new cohort scored with the locked model (SHA-256 in `models/model4_locked/`).
2. **The untouched test is small and not fully independent.** The 31 U133A/B patients give C 0.645 (0.488–0.802). They come from the same study as GSE22762, and their outcomes had already been analysed for Models 1–2 (Model 4 was locked before it was scored on them); a specification trained without GSE22762 reaches only 0.590 on them (section 8c). No other public, untouched TTFT expression cohort with usable annotation was found (O-CLL1 / GSE40570 has no public outcomes; GSE123075 lacks public gene annotation, section 8c). The highest-value next step is the frozen weights in a genuinely independent cohort under a registered plan.
3. **The genes are not specific.** Random 1,000-gene sets fitted the same way come close to Model 4, and in ICGC their average is slightly higher (section 6). The finding is a broadly distributed prognostic expression signal captured by a multicohort score, not a uniquely superior gene signature.
4. **Transductive gene filter.** The main analysis chooses the composition-linked genes from the expression (never the outcomes) of all four cohorts, including the held-out one. Choosing them from the training cohorts only gives the same accuracy (step 21). Within-cohort scaling and the shared-gene list also use the held-out cohort's expression.
5. **Clinical utility is not shown.** Model 4 uses 1,000 genes; it is scaled within a batch (single patients can be ranked against a same-platform reference, but absolute levels shift across sample types; section 7); calibration slopes vary between cohorts (0.32 to 1.95); and it is compared only with the CLL-IPI factors available in public data (IGHV, TP53, age; β2-microglobulin missing and Rai stage recorded for only 21 patients), not with the complete CLL-IPI or IPS-E. IPS-E (IGHV, lymphocyte count, palpable nodes) is the most relevant benchmark for early, asymptomatic CLL and could not be evaluated. Single-patient scoring depends on the reference distribution: switching the reference between the two microarray cohorts shifted the mean score by up to 2.76 SD (section 7). Absolute treatment probabilities are not established. It is a research model, not a clinical assay.
6. **Biological independence is not proven.** Removing composition-linked genes ("composition-filtered") does not prove that the remaining signal comes only from leukemic cells; weaker composition effects may remain. Much of the score is an IGHV-linked program (41 of the top 50 genes differ by IGHV status), and it is weak within unmutated IGHV (C 0.55); the within-mutated-IGHV result (C 0.67) is exploratory and should be reported next to the unmutated one.

7. **Modest added discrimination beyond known transcriptional subtypes.** In CLL-map the transported score is statistically independent of the published CLL-map expression clusters (HR 1.39–1.55 per SD) but adds only ΔC +0.004 to +0.010 beyond them (exploratory); the fully nested in-CLL-map score adds +0.025 to +0.046 (step 24), partly because it is trained on the same cohorts; adjusted for every public molecular marker (genomics, clusters, epitype, epiCMIT, IGLV3-21 R110) its effect is attenuated (HR 1.20–1.32, borderline). Comparison with the chromatin-activation balance score (Chapaprieta 2025) has not been made.
8. **Heterogeneity between cohorts.** I² 76–81%; GSE39671 is consistently weakest (C 0.64, calibration slope 0.32).
9. **A single gene captures much of the signal.** LPL alone reaches C 0.63–0.78; Model 4 is better pooled (+0.038) but not clearly within each cohort.
10. **GSE22762 time origin and treatment status** are not stated by the source; the analysis assumes time from sampling, and some patients may have been pretreated (section 8c). Internal checks are consistent with a sampling origin, and the headline results hold without GSE22762, but the U133A/B test depends on it.
11. **Cross-platform transfer has limits.** A model trained on the two microarray cohorts alone ranks CLL-map RNA-seq patients only at C 0.59; the multicohort score's CLL-map accuracy depends on RNA-seq training data. GSE39671 is the weakest cohort in every analysis (C 0.61–0.64; calibration slope 0.32).

Also: CLL-map ICGC and DFCI share a processing pipeline; time runs from sampling, not diagnosis, and cohorts differ in case mix and follow-up; deaths before treatment are censored in the main analysis (a Fine-Gray analysis gives the same conclusion, section 8); confidence intervals fix the fitted model, so they leave out model-selection and fitting uncertainty; Model 1 in GSE22762 is 0.720 with its development scaler (Fig 1) and 0.722 with within-cohort scaling (sections 5–6).

## Credits

The banner uses two real CLL blood-smear photos from Wikimedia Commons (Mary Ann Thompson, CC BY-SA 3.0; Ed Uthman, CC BY-SA 2.0), animated by `tools/make_photo_banner.py`. The banner and photos are licensed CC BY-SA, not MIT; see [`docs/assets/photos/ATTRIBUTION.md`](docs/assets/photos/ATTRIBUTION.md).

## Citation

See [`CITATION.cff`](CITATION.cff). Preliminary work: Mehta A. *Am J Hematol* 2026;101(S4) (LL&M Congress abstract PO26).

## License

Code: MIT ([`LICENSE`](LICENSE)). Data remain under the terms of their original sources (GEO; CLL-map portal; Knisbacher et al., *Nat Genet* 2022).
