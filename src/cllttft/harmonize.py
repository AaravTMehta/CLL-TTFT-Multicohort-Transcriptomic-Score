"""Cross-platform harmonisation of the four TTFT cohorts for multicohort modelling.

Cohorts: GSE39671 (U133 Plus 2, >90% CLL cells, 130/67), GSE22762 (U133 Plus 2, PBMC, 70/35),
CLLMAP_ICGC (RNA-seq, 240/131), CLLMAP_DFCI (RNA-seq, 95/47).
Rule: gene symbols intersected across cohorts (after dropping zero-variance genes and RNA-seq genes with median
TPM < 1); every gene z-scored WITHIN each cohort, which removes platform and batch differences in location and
scale. This uses each cohort's expression (never outcomes), so a new patient needs a reference batch to be scored.
"""
import pandas as pd
from .microarray import load_cohort
from . import cllmap

COHORTS = ["GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI"]


def zscore_within(X):
    sd = X.std(ddof=0)
    X = X.loc[:, sd > 0]
    return (X - X.mean()) / X.std(ddof=0)


def load_all(include_cllmap=True):
    """Returns (data, clinical, genes, raw_variance).
    data[cohort] = (Z patients x common genes, y[time_years, event]);
    clinical = CLL-map cohort frame (None if not loaded);
    raw_variance[cohort] = per-gene variance before z-scoring (used for unsupervised gene ranking)."""
    raw = {}
    for name in ("gse39671", "gse22762"):
        X, y = load_cohort(name)
        raw[name.upper()] = (X, y[["time_years", "event"]])
    clin = None
    if include_cllmap:
        clin = cllmap.cohort()
        Xc = cllmap.log2tpm_multicohort(clin.index)
        for c in ("ICGC", "DFCI"):
            ids = clin.index[clin.cohort == c]
            raw[f"CLLMAP_{c}"] = (Xc.loc[ids], clin.loc[ids, ["time_years", "event"]])
    genes = sorted(set.intersection(*[set(zscore_within(X).columns) for X, _ in raw.values()]))
    data = {k: (zscore_within(X)[genes], y.astype(float)) for k, (X, y) in raw.items()}
    rawvar = {k: X[genes].var() for k, (X, _) in raw.items()}
    return data, clin, genes, rawvar


# ---- model variants -------------------------------------------------------------------------------
# full              all shared genes (Model 3)
# composition_free  shared genes minus the 378 cell-composition-linked genes defined in step 15 (marker genes and
#                   genes with average within-cohort |r| >= 0.4 with a platelet / myeloid / erythroid / T-NK score;
#                   expression only, no outcomes). Main model from Dec 4, 2026 (Model 4).
VARIANTS = ("full", "composition_free")


def variant_genes_excluded(variant):
    if variant == "full":
        return set()
    if variant == "composition_free":
        from .paths import RESULTS
        return set(pd.read_csv(RESULTS / "15_cell_composition" / "genes_dropped.csv").gene)
    raise ValueError(f"unknown variant {variant!r}; choose from {VARIANTS}")


def load_variant(variant="full", include_cllmap=True):
    """load_all() restricted to the genes of a model variant."""
    data, clin, genes, rawvar = load_all(include_cllmap=include_cllmap)
    drop = variant_genes_excluded(variant)
    if not drop:
        return data, clin, genes, rawvar
    keep = [g for g in genes if g not in drop]
    return {k: (Z[keep], y) for k, (Z, y) in data.items()}, clin, keep, {k: v[keep] for k, v in rawvar.items()}


def suffix(variant):
    return "" if variant == "full" else f"_{variant}"
