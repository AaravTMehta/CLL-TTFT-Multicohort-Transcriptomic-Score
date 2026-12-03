"""Shared loaders and scoring for the pre-registered analyses (osf.io/u5fsh, vepmd, Addendum 2).

Data files are NOT in the repository (patient-level). Set CLL_DATA to the folder that holds them
(default: ../data/raw relative to the repo). File names are the ones produced by the
original pipeline (scripts 00-07) or downloaded from GEO / CLL-map.
"""
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines.utils import concordance_index

REPO = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("CLL_DATA", REPO.parent / "data" / "raw"))
RESULTS = REPO / "analyses" / "results"
SEED_A2 = 20261203


def sha256(path, n=12):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:n] if n else h.hexdigest()


def load_cohort(name):
    """name: 'gse39671' (development) or 'gse22762' (GPL570 external, n = 70).
    Returns X (patients x genes, log2 expression) and y (time_years, event) in the same order."""
    X = pd.read_csv(DATA / f"{name}_X_gene_aligned.tsv.gz", sep="\t", index_col=0)
    y = pd.read_csv(DATA / f"{name}_survival_aligned.csv", index_col=0)
    y = y.loc[X.index]
    return X, y


def model1():
    """Locked Model 1: coefficients (gene -> weight) plus development mean/SD from the locked scaler."""
    import joblib
    import warnings
    lock = REPO / "model" / "locked"
    feats = json.loads((lock / "compact_cox_elastic_net_feature_list_gse39671.json").read_text())
    coef = pd.read_csv(lock / "compact_cox_elastic_net_coefficients_gse39671.csv").set_index("gene")["coefficient"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc = joblib.load(lock / "compact_cox_elastic_net_scaler_gse39671.joblib")
    return pd.DataFrame({"weight": coef.loc[feats].values, "dev_mean": sc.mean_, "dev_sd": sc.scale_}, index=feats)


def model2():
    w = pd.read_csv(REPO / "model2" / "model2_locked_weights.csv").set_index("gene")
    return w[["weight", "dev_mean", "dev_sd"]]


def score(X, model, mode="within"):
    """Linear predictor. mode='within': z-score each gene within the cohort (pre-registered external rule);
    mode='dev': use development mean/SD (original locked validation). Unmeasured genes contribute 0.
    Returns (score Series, number of model genes measured)."""
    genes = [g for g in model.index if g in X.columns]
    sub = X[genes]
    if mode == "within":
        Z = (sub - sub.mean()) / sub.std(ddof=0)
    else:
        Z = (sub - model.loc[genes, "dev_mean"]) / model.loc[genes, "dev_sd"]
    Z = Z.fillna(0.0)
    return pd.Series(Z.values @ model.loc[genes, "weight"].values, index=X.index), len(genes)


def cindex(time, event, risk):
    """Harrell's C, higher risk = earlier event."""
    return concordance_index(np.asarray(time), -np.asarray(risk), np.asarray(event))


def save_json(obj, name):
    RESULTS.mkdir(parents=True, exist_ok=True)
    p = RESULTS / name
    p.write_text(json.dumps(obj, indent=2, default=float))
    return p
