"""O1 — Clinical / genomic benchmark for TTFT in CLL-map (ICGC + DFCI, n = 335, 178 events).

Purpose: set the bar any expression model must beat. No expression data used.
Models (ridge Cox, penalizer 0.1, features standardised inside each training fold, missing -> training median):
  B0 IGHV only
  B1 IGHV + age + sex
  B2 IGHV + TP53 (del17p or mut) + ATM (del11q or mut) + tri12 + del13q   (classic FISH-era panel)
  B3 B2 + NOTCH1, SF3B1, BIRC3, EGR2, XPO1, NFKBIE, POT1, MYD88 + age + sex  (full genomic)
Plus, as published comparators (not fitted by us): CLL-map expression cluster (one-hot) and epitype.
Validation: 10 x 5-fold CV stratified by cohort x event. Also leave-one-cohort-out (train ICGC -> test DFCI and reverse).
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cllmap_data import cohort  # noqa: E402
from cv_utils import cidx, ridge_cox, repeated_cv, standardise, impute_train_median  # noqa: E402

e = cohort()
T, E = e.time_years.values, e.event.values
strata = (e.cohort + "_" + e.event.astype(str)).values

SETS = {
    "B0_IGHV": ["U_CLL"],
    "B1_IGHV_age_sex": ["U_CLL", "age", "male"],
    "B2_IGHV_FISHpanel": ["U_CLL", "TP53_any", "ATM_any", "tri12", "del13q"],
    "B3_full_genomic": ["U_CLL", "TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut", "BIRC3mut",
                        "EGR2mut", "XPO1mut", "NFKBIEmut", "POT1mut", "MYD88mut", "age", "male"],
}
ec = pd.get_dummies(e.expression_cluster, prefix="EC").astype(float)
ec[e.expression_cluster.isna()] = np.nan
ep = pd.get_dummies(e.cll_epitype.replace("unclassified", np.nan), prefix="EPI").astype(float)
ep[e.cll_epitype.isna() | (e.cll_epitype == "unclassified")] = np.nan
e = e.join(ec).join(ep)
SETS["P1_expression_cluster_published"] = list(ec.columns)
SETS["P2_IGHV_plus_expression_cluster"] = ["U_CLL"] + list(ec.columns)
SETS["P3_epitype_published"] = list(ep.columns)


def make_fp(cols):
    A = e[cols].values.astype(float)

    def fp(tr, te):
        a, b = impute_train_median(A[tr], A[te])
        a, b = standardise(a, b)
        w = ridge_cox(a, T[tr], E[tr], 0.1)
        return b @ w
    return fp


out = {"n": int(len(e)), "events": int(E.sum()), "models": {}}
for name, cols in SETS.items():
    r = repeated_cv(make_fp(cols), len(e), strata, T, E)
    # leave-one-cohort-out
    loco = {}
    for held in ["ICGC", "DFCI"]:
        tr = np.where(e.cohort != held)[0]; te = np.where(e.cohort == held)[0]
        loco[held] = cidx(T[te], E[te], make_fp(cols)(tr, te))
    r["loco"] = loco
    r["n_features"] = len(cols)
    r["n_missing_any"] = int(e[cols].isna().any(axis=1).sum())
    out["models"][name] = r
    print(f"{name:36s} CV C {r['oof_mean']:.3f} (fold {r['fold_mean']:.3f}±{r['fold_sd']:.3f})  "
          f"ICGC {loco['ICGC']:.3f}  DFCI {loco['DFCI']:.3f}  missing {r['n_missing_any']}")

res = HERE.parent / "results"; res.mkdir(exist_ok=True)
(res / "o1_clinical_genomic_baseline.json").write_text(json.dumps(out, indent=2))
