"""Locked models and scoring.

Model 1  30-gene ridge Cox, GSE39671 only (locked June 2026; hashed Dec 2, 2026; OSF u5fsh)
Model 2  50-gene ridge Cox, top-50-variance genes, GSE39671 only (locked Dec 2, 2026; OSF vepmd)
Model 3  200-gene ridge Cox, four cohorts pooled with cohort strata (locked Dec 4, 2026; not pre-registered)
Model 4  MAIN MODEL. 1,000-gene ridge Cox on the composition-filtered gene set, four cohorts, cohort strata
         (locked Dec 4, 2026; not pre-registered)
Each loader returns a DataFrame indexed by gene with a 'weight' column (and dev_mean / dev_sd where defined).
"""
import json
import warnings
import pandas as pd
from .paths import MODELS


def model1():
    import joblib
    d = MODELS / "model1_locked"
    feats = json.loads((d / "compact_cox_elastic_net_feature_list_gse39671.json").read_text())
    coef = pd.read_csv(d / "compact_cox_elastic_net_coefficients_gse39671.csv").set_index("gene")["coefficient"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc = joblib.load(d / "compact_cox_elastic_net_scaler_gse39671.joblib")
    return pd.DataFrame({"weight": coef.loc[feats].values, "dev_mean": sc.mean_, "dev_sd": sc.scale_}, index=feats)


def model2():
    w = pd.read_csv(MODELS / "model2_locked" / "model2_locked_weights.csv").set_index("gene")
    return w[["weight", "dev_mean", "dev_sd"]]


def model3():
    return pd.read_csv(MODELS / "model3_locked" / "model3_locked_weights.csv").set_index("gene")[["weight"]]


def model4():
    return pd.read_csv(MODELS / "model4_locked" / "model4_locked_weights.csv").set_index("gene")[["weight"]]


def score(X, model, mode="within"):
    """Linear predictor (higher = earlier treatment).
    mode='within': z-score each model gene within the cohort being scored (pre-registered external rule);
    mode='dev'   : use the development mean/SD stored with the model (original Model 1 validation).
    Unmeasured genes contribute 0. Returns (risk Series, number of model genes measured)."""
    genes = [g for g in model.index if g in X.columns]
    sub = X[genes]
    if mode == "within":
        Z = (sub - sub.mean()) / sub.std(ddof=0)
    else:
        Z = (sub - model.loc[genes, "dev_mean"]) / model.loc[genes, "dev_sd"]
    Z = Z.fillna(0.0)
    return pd.Series(Z.values @ model.loc[genes, "weight"].values, index=X.index), len(genes)
