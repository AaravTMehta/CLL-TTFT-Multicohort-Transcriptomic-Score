"""GPL570 microarray cohorts produced by the June 2026 pipeline (legacy/june2026_pipeline, scripts 01-02).

gse39671  development cohort, blood leukemia cells (GEO: PBMC; only samples >90% CD5+CD19+), n = 130 (67 events)
gse22762  external cohort (Herold et al.), PBMC, GPL570 samples with time to treatment, n = 70 (35 events)
Values: log2 expression, one column per gene symbol. Survival: time_years, event (1 = treated).
"""
import pandas as pd
from .paths import DATA


def load_cohort(name):
    """Returns (X patients x genes, y DataFrame[time_years, event]) in the same patient order."""
    X = pd.read_csv(DATA / f"{name}_X_gene_aligned.tsv.gz", sep="\t", index_col=0)
    y = pd.read_csv(DATA / f"{name}_survival_aligned.csv", index_col=0)
    return X, y.loc[X.index]
