# Data

Patient-level inputs are **not** stored in this repository. All of them come from public sources. Place them in `data/raw/` (git-ignored), or point `CLL_DATA` to another folder, then run:

```bash
make verify        # checks every file against config/data_manifest.tsv (SHA-256)
```

## Required for `make all`

| File | Source | How it is produced |
|---|---|---|
| `gse39671_X_gene_aligned.tsv.gz`, `gse39671_survival_aligned.csv` | GEO [GSE39671](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39671) (Chuang et al., *Blood* 2012) | `legacy/june2026_pipeline/01_download_and_audit.py` → `02_process_expression.py` (GPL570 probes → gene symbols, log2; time from sample to first treatment) |
| `gse22762_X_gene_aligned.tsv.gz`, `gse22762_survival_aligned.csv` | GEO [GSE22762](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22762) (Herold et al., *Leukemia* 2011), GPL570 samples | same scripts; 70 of 107 GPL570 samples have time to treatment in GEO (the other 37 are annotated NA) |
| `participants.kpqxtc.tsv`, `treatments.byli0k.tsv`, `icomut_data.20220413.tsv`, `cllmap_rnaseq_tpms_full.tsv.gz` | CLL-map data portal (Knisbacher et al., *Nat Genet* 2022;54:1664–74, doi:10.1038/s41588-022-01140-w) | downloaded as is |

The two processed GEO files are outputs of the June 2026 pipeline. Their hashes were recorded on Dec 3, 2026, and every analysis checks them before running. Re-running the legacy scripts from the raw GEO series matrices regenerates them.

Also required (all from GEO; hashes in the manifest):

| File | Used by |
|---|---|
| `GSE28654_series_matrix.txt.gz`, `GSE51529-GPL6244_series_matrix.txt.gz`, `GSE9992_series_matrix.txt.gz` | step 06 (WP3a: IGHV-labelled cohorts, no time to treatment) |
| `GSE22762-GPL96_series_matrix.txt.gz`, `GSE22762-GPL97_series_matrix.txt.gz` | step 08 (WP2a: 31 U133A/B patients) |
| `GPL570.annot.gz`, `GPL6244.annot.gz`, `GPL96.annot.gz`, `GPL97.annot.gz` | probe → gene annotation for the above |
| `Mosquera2019_Table_2.xlsx` | step 18 (Mosquera Orgueira 2019, Front Oncol, Supplementary Table 2) |
| `GSE123075_series_matrix.txt.gz`, `GSE123075_foldchange.txt.gz` (GEO series matrix and supplementary file of GSE123075) | step 26 (feasibility gate of the independent test planned in `prereg/ADDENDUM4_GSE123075_PLAN.md`; only probe-ID, transcript-type and gene-symbol columns of the supplementary file are read) |

## Optional

| File | Used by |
|---|---|
| `GSE51529-GPL6244_series_matrix.txt.gz` + `GPL6244.annot.gz`, `GSE9992_series_matrix.txt.gz` | remaining WP3a cohorts (IGHV association; no time to treatment) |
| `GSE22762-GPL570_series_matrix.txt.gz` | regenerates the processed GSE22762 gene matrix with `src/cllttft/geo.py` (verified identical) |
| `NIHMS1882834-supplement-Knisbacher_SuppTable.xlsx`, `samples.byli0k.tsv`, `scll_icgc_to_cllmap_converter_20220217.tsv` | reference only |

## Cohort definitions (fixed Dec 2, 2026, before any scoring)

- **CLL-map TTFT cohort:** RNA-seq available, untreated at sampling, cohort ICGC or DFCI, no treatment starting on or before the sample day. UCSD is excluded because it is the same centre as GSE39671 (possible patient overlap); GCLLSG and NHLBI were sampled around treatment start; MDACC has no untreated RNA-seq. Event = first treatment starting more than 0 days after the sample; otherwise censored at last follow-up. **335 patients, 178 events** (ICGC 240 / 131, DFCI 95 / 47). Code: `src/cllttft/cllmap.py`.
- **Genomics:** iCoMut calls binarised (> 0.5). TP53 = del17p or TP53 mutation; ATM = del11q or ATM mutation. 333 of 335 patients have genomic data.

## Caches

`data/cache/` holds a derived CLL-map expression matrix to speed up reruns. It is git-ignored and safe to delete (`make clean-cache`).

## Not public (step 27 only)

`herold_gse22762_treatment_status.xlsx`: treatment status at sample collection for GSE22762 patients, provided by Prof. Tobias Herold on Dec 12, 2026 (SHA-256 `de64746f…`). Not redistributable; it is never stored in this repository. Put it in a folder outside the repository, set `CLL_PRIVATE` to that folder, and run `make private`.
