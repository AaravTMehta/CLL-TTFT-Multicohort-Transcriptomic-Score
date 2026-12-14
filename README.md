<p align="center">
  <img src="docs/assets/banner.svg" width="100%" alt="CLL-TTFT: real chronic lymphocytic leukemia blood-smear photos, slowly moving as under a microscope">
  <br><sub>Real CLL blood smears by <a href="https://commons.wikimedia.org/wiki/File:Chronic_lymphocytic_leukemia.jpg">Mary Ann Thompson</a> (CC BY-SA 3.0) and <a href="https://commons.wikimedia.org/wiki/File:Chronic_Lymphocytic_Leukemia.jpg">Ed Uthman</a> (CC BY-SA 2.0), Wikimedia Commons; animated banner CC BY-SA 3.0 (<a href="docs/assets/photos/ATTRIBUTION.md">credits</a>).</sub>
</p>

<p align="center">
  <a href="https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score/actions/workflows/tests.yml"><img src="https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score/actions/workflows/tests.yml/badge.svg" alt="tests"></a>
  <img src="https://img.shields.io/badge/python-3.11%2B-3776AB" alt="Python 3.11+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2ea44f" alt="MIT license"></a>
  <a href="prereg/README.md"><img src="https://img.shields.io/badge/OSF-Models%201%E2%80%932%20registered-0d6efd" alt="OSF registrations for Models 1-2"></a>
  <img src="https://img.shields.io/badge/reproducible-make%20all%20%E2%86%92%20make%20check-8250df" alt="Reproducible">
</p>

<img src="docs/assets/logo.svg" align="right" width="270" alt="CLL-TTFT logo">

# CLL-TTFT

**Prognostic value of a gene-expression score for time to treatment in chronic lymphocytic leukemia: an analysis of four public cohorts.**
Aarav Mehta *et al.* Manuscript in preparation. Preliminary abstract: *Am J Hematol* 2026;101(S4), LL&M Congress, PO26.

[Paper → results map](docs/PAPER_MAP.md) · [Analysis steps](docs/ANALYSIS_MAP.md) · [Model card](docs/MODEL_CARD.md) · [Reproduce](#reproduce) · [Data](data/README.md) · [Cite](CITATION.cff)

A penalized Cox gene-expression score for time to treatment in CLL, built on four public cohorts (535 patients, 280 treatments; two Affymetrix U133 Plus 2.0 cohorts and two CLL-map RNA-seq cohorts) and tested by holding out each cohort in turn. Held-out C-indices range from 0.64 to 0.79 (pooled 0.73, I² 76%). In CLL-map the score stays associated with outcome after IGHV status, genomic lesions, age and sex (HR 1.73 per SD), but a score transported from other cohorts does not improve discrimination beyond IGHV status and the published CLL-map expression clusters. **Its prognostic information largely overlaps established markers; it is a research model, not a clinical assay.**

<p align="center">
  <img src="docs/figures/hero_loco.svg" width="49%" alt="Animation: each cohort is held out in turn and scored by a model trained on the other three">
  <img src="docs/figures/hero_km.svg" width="49%" alt="Animation: treatment-free curves by held-out score tertile in CLL-map">
</p>
<p align="center"><sub><b>Left:</b> leave-one-cohort-out validation with each cohort's held-out C-index. <b>Right:</b> CLL-map patients in thirds of their held-out score. Drawn from <code>results/</code> by <code>pipeline/20_readme_figures.py</code>.</sub></p>

## Main results

| | Result | Source |
|---|---|---|
| **Held-out discrimination** (nested leave-one-cohort-out) | C 0.642 (GSE39671), 0.768 (GSE22762), 0.713 (CLL-map ICGC), 0.792 (CLL-map DFCI); random-effects pooled 0.729 (0.668–0.789), I² 76%, 95% prediction interval 0.46–0.99 | steps 11, 22 |
| **Separate same-study test set** (31 GSE22762 U133A/B patients, locked weights) | Model 4 C 0.645 (0.488–0.802); Models 1 and 2: 0.686 and 0.715. With no GSE22762 outcomes in training: 0.590 | steps 08, 25 |
| **GSE22762 patients untreated at sampling** | C 0.788 (n 77); strict definition 0.775; all 101 patients 0.763 (scores trained without GSE22762 outcomes) | step 27 |
| **Adjusted association** (CLL-map, n 333) | HR 1.73 per SD (1.39–2.16) after IGHV + 12 genomic lesions + age + sex; 1.44 after IGHV + expression clusters; 1.20 (0.87–1.66) after all public markers | steps 13, 22, 29 |
| **Added discrimination, transported score** (trained without CLL-map outcomes) | ΔC −0.004 (−0.008 to −0.001) over IGHV + clusters; −0.003 (−0.006 to −0.001) over IGHV + genomics + age + sex + clusters | step 24 |
| **IGHV** | Tracks IGHV status (AUC 0.92–0.95 in three further GEO cohorts); within IGHV-mutated CLL C 0.674, within unmutated 0.551 (interaction P 0.063; exploratory) | steps 06, 29 |
| **Specificity** | Random 1,000-gene sets fitted the same way place Model 4 at the 39th–99th percentile; best single gene LPL: Model 4 better pooled (ΔC +0.038, 0.011 to 0.069) | steps 19, 23 |
| **Without GSE22762** | Held-out C 0.610 / 0.723 / 0.786; pooled 0.709 vs 0.717; CLL-map HR 1.82 per SD | step 25 |

Intervals are 95% CIs. Bootstrap intervals hold fitted scores fixed, so they omit model-selection uncertainty.

### Figures

<p align="center"><img src="docs/figures/fig1_heldout_discrimination.png" width="720" alt="Figure 1: held-out C-index by cohort for Models 4, 3 and 1"></p>
<p align="center"><sub><b>Figure 1.</b> Held-out C-index (95% CI) per cohort. Model 4 locked specification (dark blue; configuration chosen with all cohorts, optimistic), Model 4 and Model 3 nested procedures, and the locked Model 1.</sub></p>

<p align="center"><img src="docs/figures/fig2_km_heldout_by_cohort.png" width="720" alt="Figure 2: Kaplan-Meier by held-out score tertile in each cohort"></p>
<p align="center"><sub><b>Figure 2.</b> Time to treatment by tertile of the held-out score in each cohort, with numbers at risk and log-rank P.</sub></p>

<p align="center"><img src="docs/figures/fig3_km_mcll.png" width="480" alt="Figure 3: Kaplan-Meier by score tertile in IGHV-mutated CLL"></p>
<p align="center"><sub><b>Figure 3.</b> Time to treatment in IGHV-mutated CLL by tertile of the held-out score (exploratory).</sub></p>

## Models

| Model | What it is | Status | Files |
|---|---|---|---|
| **Model 4** (main) | Ridge Cox (penalty 1) on the top 1,000 of 10,290 composition-filtered genes, baseline hazard stratified by cohort, fit on all 535 patients | Post hoc; locked Dec 4, 2026 | [`models/model4_locked/`](models/model4_locked) |
| Model 3 | Same 16 configurations and nested procedure on all 10,668 shared genes, no composition filter (locked: top 200 genes by variance, penalty 1) | Post hoc comparator | [`models/model3_locked/`](models/model3_locked) |
| Model 2 | Ridge Cox on the 50 most variable GSE39671 genes, penalty 10 | Pre-registered ([osf.io/vepmd](https://osf.io/vepmd)) | [`models/model2_locked/`](models/model2_locked) |
| Model 1 | Locked 30-gene ridge Cox signature from GSE39671 | Retrospectively registered ([osf.io/u5fsh](https://osf.io/u5fsh)) | [`models/model1_locked/`](models/model1_locked) |

Every locked model has a `SHA256SUMS` file (`sha256sum -c SHA256SUMS`). Held-out C-index of each model:

| Held-out cohort | n / events | **Model 4 procedure** | Model 4 locked specification | Model 3 procedure | Model 1 |
|---|---|---|---|---|---|
| GSE39671 · U133 Plus 2.0 | 130 / 67 | **0.642** (0.574–0.706) | 0.642 | 0.652 (0.585–0.713) | development cohort |
| GSE22762 · U133 Plus 2.0 | 70 / 35 | **0.768** (0.694–0.843) | 0.802 | 0.805 (0.742–0.865) | 0.720 |
| CLL-map ICGC · RNA-seq | 240 / 131 | **0.713** (0.671–0.756) | 0.726 | 0.699 (0.655–0.746) | 0.602 (0.543–0.656) |
| CLL-map DFCI · RNA-seq | 95 / 47 | **0.792** (0.731–0.849) | 0.790 | 0.781 (0.711–0.842) | 0.688 (0.608–0.764) |

*Procedure* = the configuration is chosen and fitted without the held-out cohort (the primary estimate). *Locked specification* = Model 4's own configuration refit without the held-out cohort; optimistic, because that configuration was chosen with all four cohorts.

## Method in brief

```mermaid
flowchart LR
    subgraph IN["Four cohorts with time to treatment"]
        A["GSE39671<br/>U133 Plus 2.0<br/>130 pts / 67 events"]
        B["GSE22762<br/>U133 Plus 2.0 · PBMC<br/>70 / 35"]
        C["CLL-map ICGC<br/>RNA-seq<br/>240 / 131"]
        D["CLL-map DFCI<br/>RNA-seq<br/>95 / 47"]
    end
    IN --> H["10,668 shared genes<br/>z-scored within cohort"]
    H --> F["Remove 378<br/>composition-linked genes"]
    F --> L["Nested leave-one-cohort-out<br/>16 fixed configurations"]
    L --> V["Held-out C per cohort"]
    L --> M4["Model 4 (locked)<br/>1,000 genes · stratified ridge Cox"]
    V --> R["CLL-map: IGHV, genomics,<br/>expression clusters"]
```

1. **Harmonise.** Genes measured on every platform are z-scored within each cohort, which aligns microarray and RNA-seq data but means the score needs a batch of samples.
2. **Filter composition.** Genes tied to platelet, myeloid, red-cell or T/NK content are removed (expression only, no outcomes). Choosing them from training cohorts only gives the same accuracy (step 21).
3. **Validate.** Each cohort is held out in turn; the other three choose one of 16 pre-fixed configurations and fit it; the held-out cohort is scored once.
4. **Lock.** Model 4 is refit on all four cohorts and hashed.
5. **Test against known markers** in CLL-map: IGHV, 12 genomic lesions, age, sex, the published expression clusters, DNA-methylation epitype and epiCMIT.

## Cohorts

| Cohort | Platform · sample | n | Events | Median time to treatment (y) | Median follow-up (y) |
|---|---|---|---|---|---|
| GSE39671 | U133 Plus 2.0 · blood CLL cells | 130 | 67 | 4.91 | 4.88 |
| GSE22762 (GPL570) | U133 Plus 2.0 · PBMC | 70 | 35 | 2.25 | 3.14 |
| CLL-map ICGC | RNA-seq · CLL cells | 240 | 131 | 3.74 | 7.19 |
| CLL-map DFCI | RNA-seq · CLL cells | 95 | 47 | 10.74 | 9.88 |
| GSE22762 (U133A+B), test set | U133A + U133B · PBMC | 31 | 21 | 1.56 | 2.95 |

Time runs from sample collection in every cohort. In GSE22762, 7 of 70 GPL570 patients (status unknown for 6) and 11 of 31 U133A/B patients were treated before sampling; for them the event is the next treatment. Age, sex, IGHV and genomics are recorded only in CLL-map. Full table with definitions: [`results/09_cohort_characteristics/`](results/09_cohort_characteristics).

## Reproduce

```bash
git clone https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score.git
cd CLL-TTFT-Multicohort-Transcriptomic-Score
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
make install          # exact package versions from requirements.txt
make test             # runs without patient data (data-dependent tests are skipped)
make all              # ~75 min on 2 CPU cores: every step, then the figures
make check            # results byte-identical, figures pixel-identical to the committed versions
make check-numeric    # on another machine: numbers agree to 1e-8
```

Every step is deterministic (fixed seeds, pinned packages). The [analysis map](docs/ANALYSIS_MAP.md) lists what each step does; the [paper map](docs/PAPER_MAP.md) gives the result file behind every number in the paper.

**Data.** All expression and clinical data are public (GEO; the CLL-map portal) and are not redistributed here. [`data/README.md`](data/README.md) says where each file comes from; [`config/data_manifest.tsv`](config/data_manifest.tsv) lists its SHA-256. Put the files in `data/raw/` (or set `CLL_DATA`) and run `make verify`. GSE22762 treatment status at sampling (step 27) comes from the original study investigators, is not public and is not in this repository; `make private` runs that step for anyone holding the file. Only aggregate results are committed.

## Score a new cohort

```python
import pandas as pd
from cllttft.models import model4, score

X = pd.read_csv("my_cohort_log2_expression.csv", index_col=0)   # patients × gene symbols, log2 scale
risk, n_measured = score(X, model4(), mode="within")           # higher = earlier treatment
```

Genes are z-scored within the cohort supplied, so score a batch of patients and report how many of the 1,000 genes were measured. The score ranks patients; absolute risk is not calibrated.

## Limitations

- **Post hoc.** Model 4 was developed after the training outcomes were known; the OSF registrations cover Models 1–2 only. The only test of the final weights is small (31 patients) and from the same study as a training cohort.
- **Overlap with known markers.** The score largely tracks IGHV status, and a transported score does not improve discrimination beyond IGHV status and the CLL-map expression clusters.
- **Not a gene signature.** Random gene sets perform about as well; the signal is a broad, IGHV-linked expression program.
- **Heterogeneity and transfer.** I² 76%; a score trained on the microarray cohorts alone reaches C 0.589 in CLL-map; scores depend on within-batch standardisation.
- **Clinical benchmarks.** β2-microglobulin and lymphocyte count are not public and Rai stage is recorded for 21 of 335 patients, so the full CLL-IPI and IPS-E could not be computed.

## Citation and license

Cite via [`CITATION.cff`](CITATION.cff). Code: MIT ([`LICENSE`](LICENSE)). Banner and photos: CC BY-SA ([credits](docs/assets/photos/ATTRIBUTION.md)). Data remain under the terms of their sources (GEO; CLL-map, Knisbacher et al., *Nat Genet* 2022).
