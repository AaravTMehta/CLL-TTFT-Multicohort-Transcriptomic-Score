"""Expression loaders for the four TTFT cohorts, harmonised for cross-platform modelling.

Cohorts: GSE39671 (U133 Plus 2, purified CLL, 130/67), GSE22762 (U133 Plus 2, PBMC, 70/35),
CLL-map ICGC (RNA-seq, 240/131), CLL-map DFCI (RNA-seq, 95/47).
Harmonisation: gene symbols intersected; RNA-seq -> log2(TPM + 1) with duplicate symbols averaged;
then every gene is z-scored WITHIN each cohort (removes platform/batch location and scale; the
same rule the pre-registration fixed for external scoring). Genes with zero variance or
low RNA-seq expression (median TPM < 1 across the 335 patients) are dropped before intersecting.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from common import DATA, load_cohort  # noqa: E402
from cllmap_data import cohort as cllmap_cohort  # noqa: E402

CACHE = DATA / "_cache_cllmap_log2tpm.parquet"
ALIASES = {"IL8": "CXCL8"}  # GENCODE v19 symbol -> current symbol used on the arrays


def cllmap_expression(ids):
    if CACHE.exists():
        return pd.read_parquet(CACHE)
    df = pd.read_csv(DATA / "cllmap_rnaseq_tpms_full.tsv.gz", sep="\t", index_col=0)
    sym = df.pop("Description").replace(ALIASES)
    cols = [c for c in df.columns if c in set(ids)]
    tpm = df[cols]
    tpm = tpm.groupby(sym.values).mean()            # duplicate symbols -> mean TPM
    keep = tpm.median(axis=1) >= 1.0
    out = np.log2(tpm[keep] + 1).T                   # patients x genes
    out.to_parquet(CACHE)
    return out


def zscore_within(X):
    sd = X.std(ddof=0)
    X = X.loc[:, sd > 0]
    return (X - X.mean()) / X.std(ddof=0)


def load_all(include_cllmap=True):
    """Returns dict cohort -> (Z patients x common genes, survival DataFrame[time_years, event]) and the clinical frame."""
    out = {}
    for name in ["gse39671", "gse22762"]:
        X, y = load_cohort(name)
        out[name.upper()] = (X, y[["time_years", "event"]])
    clin = None
    if include_cllmap:
        clin = cllmap_cohort()
        Xc = cllmap_expression(clin.index)
        missing = set(clin.index) - set(Xc.index)
        assert not missing, f"{len(missing)} cohort patients lack RNA-seq columns, e.g. {sorted(missing)[:3]}"
        for c in ["ICGC", "DFCI"]:
            ids = clin.index[clin.cohort == c]
            out[f"CLLMAP_{c}"] = (Xc.loc[ids], clin.loc[ids, ["time_years", "event"]])
    common = sorted(set.intersection(*[set(zscore_within(X).columns) for X, _ in out.values()]))
    res = {k: (zscore_within(X)[common], y.astype(float)) for k, (X, y) in out.items()}
    return res, clin, common
