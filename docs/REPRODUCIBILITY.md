# Reproduction guide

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

Every step is deterministic (fixed seeds, pinned packages). The [analysis map](ANALYSIS_MAP.md) lists what each step does; the [paper map](PAPER_MAP.md) gives the result file behind every number in the paper.

**Data.** All expression and clinical data are public (GEO; the CLL-map portal) and are not redistributed here. [`data/README.md`](../data/README.md) says where each file comes from; [`config/data_manifest.tsv`](../config/data_manifest.tsv) lists its SHA-256. Put the files in `data/raw/` (or set `CLL_DATA`) and run `make verify`. GSE22762 treatment status at sampling (step 27) comes from the original study investigators, is not public and is not in this repository; `make private` runs that step for anyone holding the file. Only aggregate results are committed.


## Verification boundaries

The public pipeline excludes step 27, which requires authorized access to non-public treatment-status data. Preserve the committed aggregate output when reproducing public steps. Do not redistribute restricted inputs. Exact checks are environment dependent; numeric checks allow the documented tolerance. See [analysis map](ANALYSIS_MAP.md) and [paper map](PAPER_MAP.md).
