<p align="center">
  <img src="docs/assets/banner.svg" width="100%" alt="CLL-TTFT: animated illustration of a chronic lymphocytic leukemia blood smear">
</p>

<p align="center">
  <a href="https://github.com/AaravTMehta/CLL-TTFT-Transcriptomic-Survival-Model/actions/workflows/tests.yml"><img src="https://github.com/AaravTMehta/CLL-TTFT-Transcriptomic-Survival-Model/actions/workflows/tests.yml/badge.svg" alt="tests"></a>
  <img src="https://img.shields.io/badge/python-3.11%2B-3776AB" alt="Python 3.11+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2ea44f" alt="MIT license"></a>
  <a href="https://osf.io/u5fsh"><img src="https://img.shields.io/badge/pre--registered-OSF%20u5fsh-0d6efd" alt="Pre-registered on OSF"></a>
  <img src="https://img.shields.io/badge/reproducible-make%20all%20%E2%86%92%20make%20check-8250df" alt="Reproducible">
</p>

<p align="center">
  <a href="#how-it-works">How it works</a> ·
  <a href="#main-results">Results</a> ·
  <a href="#reproduce-everything">Reproduce</a> ·
  <a href="docs/ANALYSIS_MAP.md">Analysis map</a> ·
  <a href="docs/MODEL_CARD.md">Model card</a> ·
  <a href="data/README.md">Data</a> ·
  <a href="#limitations">Limitations</a> ·
  <a href="CITATION.cff">Cite</a>
</p>

# CLL-TTFT

**Transcriptomic prediction of time to first treatment (TTFT) in chronic lymphocytic leukemia.** A gene-expression risk score developed and validated across four public CLL cohorts (535 patients; two microarray platforms and RNA-seq; several centres), tested against IGHV status and the modern genomic risk panel in the same patients, and dissected into its tumor-burden and tumor-intrinsic parts.

> [!NOTE]
> Manuscript in preparation. Preliminary version: authors' abstract, *American Journal of Hematology* 101(S4), 2026 (LL&M Congress, PO26). These are research findings, not a clinical tool.

### Key findings at a glance

| | |
|---|---|
| **Honest cross-cohort accuracy** | C 0.81 / 0.78 / 0.70 in cohorts the model never saw (nested leave-one-cohort-out) |
| **Beats IGHV + genomics** | +0.049 C over IGHV + TP53/ATM/tri12/del13q/NOTCH1/SF3B1 + age + sex (95% CI +0.021 to +0.079) |
| **Absorbs the genomic markers** | adding genomics to the expression score adds nothing (−0.008) |
| **Independent prognostic factor** | HR 1.49 per SD after adjusting for IGHV and genomics; unchanged after adjusting for cell composition |
| **Finds high-risk mutated-IGHV patients** | within M-CLL, log-rank p = 8 × 10⁻⁷ |
| **What the signal is made of** | a broad expression program (random-signature test), with a large tumor-burden (cell-composition) component and a tumor-intrinsic residual |

## How it works

```mermaid
flowchart LR
    subgraph IN["Four TTFT cohorts"]
        A["GSE39671<br/>U133 Plus 2 · purified CLL<br/>130 pts / 67 events"]
        B["GSE22762<br/>U133 Plus 2 · PBMC<br/>70 / 35"]
        C["CLL-map ICGC<br/>RNA-seq<br/>240 / 131"]
        D["CLL-map DFCI<br/>RNA-seq<br/>95 / 47"]
    end
    IN --> H["Harmonise<br/>shared genes (10,668)<br/>z-score within cohort"]
    H --> L["Nested leave-one-cohort-out<br/>16 fixed model configurations<br/>config chosen on training cohorts only"]
    L --> V["Held-out C per cohort<br/>(honest estimate)"]
    L --> M3["Model 3 (locked)<br/>200 genes · stratified ridge Cox<br/>fit on all 535 patients"]
    C & D --> G["IGHV + genomics<br/>(CLL-map)"]
    V --> R["Beyond IGHV + genomics?<br/>within-IGHV · multivariable Cox<br/>td-AUC · KM"]
    G --> R
```

1. **Harmonise.** Gene symbols are intersected across platforms. Each gene is z-scored *within* each cohort, which removes platform and batch differences in level and scale.
2. **Choose and validate honestly.** Each cohort is held out in turn. The remaining cohorts choose among 16 pre-fixed configurations (gene ranking × penalty) by their own leave-one-cohort-out C, and the chosen model scores the held-out cohort once. A cohort's outcomes never touch its own model.
3. **Lock.** The final model (Model 3) is refitted on all four cohorts with a stratified ridge Cox model (a separate baseline hazard per cohort) and hashed.
4. **Test added value.** In CLL-map the score is compared with, and combined with, IGHV, FISH lesions and driver mutations.

## Main results

All numbers are produced by `make all` and stored in [`results/`](results); each one maps to a pipeline step in the [analysis map](docs/ANALYSIS_MAP.md).

### 1. Accuracy in cohorts the model never saw

| Held-out cohort | n / events | Model 3 (nested LOCO) | Model 1 (locked 30-gene) |
|---|---|---|---|
| GSE22762 · microarray · PBMC | 70 / 35 | **0.805** (0.742–0.865) | 0.720 (0.620–0.814) |
| CLL-map ICGC · RNA-seq | 240 / 131 | **0.699** (0.655–0.746) | 0.602 (0.543–0.656) |
| CLL-map DFCI · RNA-seq | 95 / 47 | **0.781** (0.711–0.842) | 0.688 (0.608–0.764) |
| GSE39671 · microarray | 130 / 67 | 0.652 (0.585–0.713) | development cohort |

Harrell's C, 95% bootstrap CI.

<img src="docs/figures/fig1_heldout_discrimination.png" width="680" alt="Held-out C by cohort, Model 3 vs Model 1">

### 2. Added value beyond IGHV and genomics

CLL-map, n = 335, 10 × 5-fold CV, with everything fitted inside training folds:

<img src="docs/figures/fig2_cllmap_benchmark.png" width="680" alt="CLL-map benchmark">

- **Gain over IGHV + genomics** (bootstrap 95% CI, step 16): expression score alone +0.049 (+0.021 to +0.079); expression added to IGHV + genomics +0.040 (+0.024 to +0.057); gain over IGHV alone +0.094 (+0.066 to +0.123). Adding genomics to the expression score adds nothing further (−0.008, −0.024 to +0.006).
- In patients the model never saw, the score stays prognostic after adjusting for IGHV, TP53, ATM, trisomy 12, del13q, NOTCH1, SF3B1, age and sex: **HR 1.49 per SD (1.21–1.82), p = 1.4 × 10⁻⁴**. Adding time from diagnosis to sampling leaves it unchanged.
- Time-dependent AUC (pooled CLL-map): **0.78 at 2 years, 0.82 at 5 years.**
- **Within mutated IGHV:** C 0.644, log-rank p = 8 × 10⁻⁷ across score tertiles. **Within unmutated IGHV:** C 0.547, log-rank p = 0.013 (97 of 116 patients were treated).

<img src="results/13_robustness/km_within_ighv.png" width="680" alt="Kaplan-Meier by score tertile within M-CLL and U-CLL">

### 3. Calibration and time-dependent AUC in each held-out cohort

Step 17:

| Held-out cohort | Calibration slope (95% CI) | td-AUC 1 y | 2 y | 3 y | 5 y |
|---|---|---|---|---|---|
| GSE22762 | 1.16 (0.91–1.66) | 0.87 | 0.90 | 0.91 | n/a* |
| CLL-map ICGC | 1.24 (0.94–1.61) | 0.73 | 0.77 | 0.81 | 0.79 |
| CLL-map DFCI | 0.98 (0.71–1.59) | 0.77 | 0.83 | 0.88 | 0.93 |
| GSE39671 | **0.32 (0.17–0.50)** | 0.72 | 0.69 | 0.69 | 0.69 |

Slopes near 1 mean the held-out risk differences are correctly scaled. In GSE39671 the predictions are too extreme (slope 0.32). \*Fewer than 10 patients untreated beyond 5 years. Kaplan-Meier curves by tertile in every cohort: `results/17_heldout_calibration_tdauc/km_heldout_by_cohort.png` (in GSE22762 the low tertile drops to 0 at 5.45 y because its single event is the last patient still under follow-up; the other 22 were censored earlier).

### 4. What the score is made of: cell composition

Step 15; marker sets and decision rule fixed before analysis. Platelet, myeloid and T/NK content predict *later* treatment on their own, consistent with a smaller leukemic fraction (lower tumor burden). By the pre-specified rule, composition is a **major component** of the score: removing it lowers held-out C by 0.03–0.10. However:
- after adjustment the score remains prognostic in GSE22762 (HR 2.73 per SD), ICGC (2.13) and DFCI (2.59), all p ≤ 5 × 10⁻⁶, but not in purified-cell GSE39671 (1.18, p = 0.26);
- a model rebuilt without any of the 378 composition-linked genes keeps held-out C 0.642 / 0.768 / 0.713 / 0.792 (GSE39671 / GSE22762 / ICGC / DFCI);
- in CLL-map the score's HR is unchanged by adding composition to IGHV + genomics (1.49, p = 0.0016), and the composition-free score is stronger (1.61, p = 7 × 10⁻⁵).

### 5. Pre-registered findings for the first-generation models (OSF u5fsh / vepmd)

 the locked 30-gene model beats random genome-wide 30-gene sets (p = 0.005) but not random sets drawn from the 100 most variable genes (p = 0.55). The prognostic signal belongs to a broad, high-variance expression program rather than to the specific genes. External calibration slope 2.58 (predictions too compressed, no overfitting). td-AUC 0.78 / 0.77 / 0.79 at 1 / 2 / 3 years. Model 2 is not better than Model 1 in CLL-map (+0.011, −0.006 to +0.029).

## Repository layout

```
├── pipeline/                numbered analysis steps (run in order; each writes results/<step>/)
│   ├── 00_verify_inputs.py              SHA-256 check of every input
│   ├── 01–05_*.py                       pre-registered analyses, Models 1–2   (OSF u5fsh, vepmd)
│   ├── 10–17_*.py                       multicohort Model 3, added value, cell composition, calibration (post hoc, Dec 2026)
│   └── 20_readme_figures.py             figures in this README
├── src/cllttft/             shared package: data loaders, Cox fitter, metrics, locked-model scoring
├── models/                  locked models (never edited; SHA256SUMS in each folder)
│   ├── model1_locked/  model2_locked/  model3_locked/
├── results/                 every number and figure, one folder per pipeline step
├── prereg/                  pre-registration and addenda (as registered on OSF)
├── config/data_manifest.tsv input files, sources and SHA-256
├── data/README.md           how to obtain the inputs (patient-level data are not in the repository)
├── docs/                    analysis map, model card, figures, assets (banner)
├── tests/                   pytest suite (locked hashes, Cox fitter, sanity gates)
├── tools/                   check_reproduction.py (used by make check) · make_banner.py (README banner)
├── legacy/june2026_pipeline original June–September 2026 pipeline (kept unchanged for the AJH abstract)
├── Makefile  pyproject.toml  requirements.txt  CITATION.cff  CHANGELOG.md  LICENSE
```

## Installation

Python ≥ 3.11 (results were produced with 3.13.18 on Linux x86-64). Runs on a laptop CPU; no GPU needed.

```bash
git clone https://github.com/AaravTMehta/CLL-TTFT-Transcriptomic-Survival-Model.git
cd CLL-TTFT-Transcriptomic-Survival-Model
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
make install          # = pip install -r requirements.txt && pip install -e . --no-deps
make test             # runs without patient data (data-dependent tests are skipped)
```

## Data

All cohorts are public. The patient-level files are **not** redistributed here. [`data/README.md`](data/README.md) explains where each file comes from, and [`config/data_manifest.tsv`](config/data_manifest.tsv) lists its SHA-256. Put the files in `data/raw/` (or set `CLL_DATA=/path/to/folder`), then run `make verify`.

## Reproduce everything

```bash
make all      # ~25 min on 2 CPU cores: verify → steps 01–05 → 10–17 → figures
make check    # tests + confirms every result is byte-identical and every figure pixel-identical to the committed versions
```

Every step is deterministic (fixed seeds, no timestamps in outputs, matplotlib defaults pinned). Steps 02 and 14 regenerate the Model 2 and Model 3 locks and assert that they equal the stored locked files. See [`docs/ANALYSIS_MAP.md`](docs/ANALYSIS_MAP.md) for what each step does, its inputs and outputs, and its status.

## Score a new cohort

```python
import pandas as pd
from cllttft.models import model3, score

X = pd.read_csv("my_cohort_log2_expression.csv", index_col=0)   # patients × gene symbols, log2 scale
risk, n_measured = score(X, model3(), mode="within")           # higher = earlier treatment
```

Genes are z-scored within the cohort you supply, so score a batch of patients (not one patient at a time) and report how many of the 200 genes were measured.

## What is pre-registered and what is not

| Label | Analyses |
|---|---|
| **Registered** (OSF u5fsh, Dec 2, 2026; Addendum 1 vepmd) | Steps 01–05: Model 1 sanity gate, Model 2 development and lock, random-signature null (WP1), calibration and td-AUC (WP4), CLL-map validation (WP2b) |
| **Post hoc** (Dec 4, 2026; outcomes of all cohorts already seen) | Steps 10–17: clinical/genomic benchmark, multicohort Model 3, integration with IGHV + genomics, robustness, cell composition, bootstrap of added value, held-out calibration |

Steps 03–05 were rebuilt on Dec 4, 2026 because the Dec 2 scripts were not committed. They reproduce the recorded results exactly, apart from bootstrap intervals in step 05 (differences ≤ 0.004; see [`docs/ANALYSIS_MAP.md`](docs/ANALYSIS_MAP.md)).

## Limitations

- **No untouched cohort.** Model 3 was developed after all four cohorts' outcomes were known. Nested leave-one-cohort-out validation keeps each cohort's outcomes out of its own model, but a new external cohort is still needed.
- **CLL-map ICGC and DFCI** share a processing pipeline and are not fully independent of each other.
- **Within-cohort standardisation** needs a reference batch; single-patient scoring is not yet supported.
- **Cell composition** is a major component of the score (step 15). The tumor-intrinsic part survives adjustment in three of four cohorts, but not in the purified-cell development cohort GSE39671. There, held-out predictions are also over-dispersed (calibration slope 0.32).
- **Time origin** is the sampling date, not diagnosis, and cohorts differ in case mix and follow-up. Absolute-risk calibration is not claimed.
- **Weak in unmutated IGHV** (C 0.55).

## Credits

The banner is an original illustration generated by `tools/make_banner.py` (Wright-Giemsa style; not patient data and not traced from any image).

## Citation

See [`CITATION.cff`](CITATION.cff). Preliminary work: Mehta A. *Am J Hematol* 2026;101(S4) (LL&M Congress abstract PO26).

## License

Code: MIT ([`LICENSE`](LICENSE)). Data remain under the terms of their original sources (GEO; CLL-map portal; Knisbacher et al., *Nat Genet* 2022).
