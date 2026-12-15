# CLL-TTFT

## Prognostic value of a gene-expression score for time to treatment in chronic lymphocytic leukemia: an analysis of four public cohorts

<a href="docs/assets/photos/ATTRIBUTION.md"><img src="docs/assets/cll-microscopy.svg" width="300" align="right" alt="Real CLL peripheral blood photomicrograph by Ed Uthman; slowly panning with decorative shading" /></a>

Aarav Mehta *et al.* | Manuscript in preparation

[Scientific results](docs/RESULTS.md) · [Model weights](#model-weights) · [Data](data/README.md) · [Reproduction](#reproduction) · [Citation](CITATION.cff)

[![Tests](https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score/actions/workflows/tests.yml/badge.svg)](https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score/actions/workflows/tests.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

## Overview

This repository develops and evaluates a penalized Cox gene-expression score for time to treatment in chronic lymphocytic leukemia (CLL). Four public cohorts spanning microarray and RNA sequencing are used for nested leave-one-cohort-out evaluation. The score captures prognostic information that largely overlaps established markers, and a transported score does not improve discrimination beyond IGHV status and published CLL-map expression clusters.

The final model was developed post hoc and is intended for research, not clinical use. See the [scientific results and limitations](docs/RESULTS.md) for detailed estimates and the distinction between nested evaluation and locked-model testing.

<sub>Cover: real CLL blood film by Ed Uthman, Wikimedia Commons, [CC BY-SA 2.0](https://creativecommons.org/licenses/by-sa/2.0/); cropped, shaded and gently animated for display. [Credits](docs/assets/photos/ATTRIBUTION.md).</sub>

```mermaid
flowchart LR
 A[Four public cohorts] --> B[Expression harmonization]
 B --> C[Composition filtering]
 C --> D[Nested cohort validation]
 D --> E[Locked model]
 D --> F[Clinical marker comparisons]
```

## Installation

```bash
git clone https://github.com/AaravTMehta/CLL-TTFT-Multicohort-Transcriptomic-Score.git
cd CLL-TTFT-Multicohort-Transcriptomic-Score
python -m venv .venv
source .venv/bin/activate
make install
make test
```

Use Python 3.11 and the pinned dependencies. On Windows, use WSL for the Makefile workflow.

## Data availability

Expression and clinical inputs are obtained from GEO and CLL-map. Follow the [data instructions](data/README.md) and [input manifest](config/data_manifest.tsv). Place inputs in `data/raw/` or set `CLL_DATA`.

Investigator-provided GSE22762 treatment-status data are non-public and are not redistributed. The associated analysis requires authorized access; only aggregate results are committed.

## Reproduction

```bash
make verify
make all
make check-numeric
```

Use `make check` for exact reproduction in the original environment. The restricted-data analysis is separate (`make private`). See the [reproduction guide](docs/REPRODUCIBILITY.md) and [paper map](docs/PAPER_MAP.md).

## Model weights

| Model | Role |
|---|---|
| [Model 4](models/model4_locked/) | Main composition-filtered multicohort model |
| [Model 3](models/model3_locked/) | Multicohort comparator |
| [Model 2](models/model2_locked/) | Registered development model |
| [Model 1](models/model1_locked/) | Original locked signature |

```python
import pandas as pd
from cllttft.models import model4, score

X = pd.read_csv("my_cohort_log2_expression.csv", index_col=0)
risk, n_measured = score(X, model4(), mode="within")
```

Rows are patients and columns are gene symbols. Within-cohort standardization requires a batch of samples; scores rank patients and are not calibrated absolute risks. See the [model card](docs/MODEL_CARD.md).

## Repository guide

| Directory | Contents |
|---|---|
| [pipeline/](pipeline/) | Numbered analysis scripts |
| [src/](src/) | Reusable Python implementation |
| [config/](config/) | Input provenance and comparator definitions |
| [models/](models/) | Locked model artifacts and checksums |
| [results/](results/) | Analysis outputs |
| [docs/](docs/) | Scientific documentation and manuscript figures |
| [prereg/](prereg/) | Registration history (Models 1–2 only) |
| [tests/](tests/) | Automated verification |
| [tools/](tools/) | Reproduction utilities |
| [legacy/](legacy/) | Historical analyses |

## Citation and license

Cite the software using [CITATION.cff](CITATION.cff). Preliminary abstract: *American Journal of Hematology* 2026;101(S4), LL&M Congress, PO26. The current manuscript is not yet published.

Code is distributed under the [MIT license](LICENSE). Data retain their source terms. Historical artwork credits are [here](docs/assets/photos/ATTRIBUTION.md).
