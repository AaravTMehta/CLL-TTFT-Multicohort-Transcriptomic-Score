"""
Step 02 — Model 2 development (origin: analyses/wp7_model2_develop.py, Dec 2, 2026).
Re-running regenerates the lock into results/02_model2_development/ and checks it against the
locked files in models/model2_locked/ (which are never overwritten).

WP7 — Model 2 development (pre-registered Addendum 1, OSF vepmd). GSE39671 ONLY (n = 130, 67 events).
No external cohort is read by this script.

Candidates (fixed, 15 configurations):
  C1  Ridge Cox on top-k variance genes, k in {50,100,200,500}, penalizer in {0.1,1,10}
  C2  Program score: PC1 of top-100-variance genes (z-scored), one Cox coefficient (sign -> higher = higher hazard)
  C3  Elastic-net Cox on top-500 variance genes, penalizer in {0.1,1}, l1_ratio 0.5
Penalty scale = lifelines' (average log-likelihood); fitted with scikit-survival for speed:
  ridge: CoxPHSurvivalAnalysis(alpha = penalizer * n_train, ties='efron')  [verified equal to lifelines, max|diff| 6e-4]
  elastic net: CoxnetSurvivalAnalysis(l1_ratio=0.5, alpha = penalizer)      [same objective form, coordinate descent]
Selection (Addendum 1): 10 repeats x 5 outer folds; each config's mean outer-fold Harrell's C;
  highest wins; any config within 0.01 of the best with fewer genes wins instead.
Internal estimate of the whole procedure: inner 3-fold CV inside each outer training fold picks the config
  (same rule); its outer-fold C is recorded. Mean, SD, 2.5-97.5 percentile reported.
All filtering, scaling, PCA and fitting use training-fold data only.
"""
import json, time, hashlib, warnings, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv
warnings.filterwarnings("ignore")
SEED = 20261202
from cllttft.paths import DATA as D, MODELS, step_dir
from cllttft.inputs import require
require("gse39671_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv")
OUT = step_dir("02_model2_development")

X = pd.read_csv(D / "gse39671_X_gene_aligned.tsv.gz", sep="\t", index_col=0)
S = pd.read_csv(D / "gse39671_survival_aligned.csv").set_index("patient_id")
X = X.loc[S.index]; assert X.shape[0] == 130 and int(S.event.sum()) == 67
T, E = S.time_years.values, S.event.values.astype(bool)
GENES = np.array(X.columns); XV = X.values

CONFIGS = [("C1", k, p) for k in (50, 100, 200, 500) for p in (0.1, 1.0, 10.0)] + [("C2", 100, None)] + [("C3", 500, p) for p in (0.1, 1.0)]
def name(c): return f"{c[0]}_k{c[1]}" + (f"_p{c[2]:g}" if c[2] is not None else "")

def fit(cfg, Xtr, Ttr, Etr):
    fam, k, pen = cfg
    var = Xtr.var(axis=0, ddof=1); idx = np.argsort(-var, kind="stable")[:k]
    mu, sd = Xtr[:, idx].mean(0), Xtr[:, idx].std(0); sd[sd == 0] = 1
    Z = (Xtr[:, idx] - mu) / sd; y = Surv.from_arrays(Etr, Ttr)
    if fam == "C1":
        b = CoxPHSurvivalAnalysis(alpha=pen * len(Ttr), ties="efron").fit(Z, y).coef_
        return dict(fam=fam, idx=idx, mu=mu, sd=sd, w=b, n_genes=int(k))
    if fam == "C2":
        Zc = Z - Z.mean(0); _, _, Vt = np.linalg.svd(Zc, full_matrices=False); load = Vt[0]
        pc = Z @ load
        b = CoxPHSurvivalAnalysis(alpha=0, ties="efron").fit(pc[:, None], y).coef_[0]
        if b < 0: load, b = -load, -b
        return dict(fam=fam, idx=idx, mu=mu, sd=sd, w=load * b, load=load, cox=b, n_genes=int(k))
    if fam == "C3":
        # single-alpha fit: a descending alpha path stops early in sksurv when the first alphas keep no genes,
        # so the registered penalty was never reached (bug found in run 1; fixed before any lock)
        m = CoxnetSurvivalAnalysis(l1_ratio=0.5, alphas=[pen], max_iter=500000).fit(Z, y)
        b = m.coef_[:, -1]
        return dict(fam=fam, idx=idx, mu=mu, sd=sd, w=b, n_genes=int((np.abs(b) > 0).sum()))

def lp(model, Xte):
    return ((Xte[:, model["idx"]] - model["mu"]) / model["sd"]) @ model["w"]

def cidx(t, e, s):
    return concordance_index_censored(e, t, s)[0]

def choose(mean_c, ngenes):
    best = max(mean_c.values()); near = [c for c in mean_c if mean_c[c] >= best - 0.01]
    return min(near, key=lambda c: (ngenes[c], -mean_c[c]))

t0 = time.time()
outer_c = {name(c): [] for c in CONFIGS}; outer_ng = {name(c): [] for c in CONFIGS}
nested = []
for r in range(10):
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=SEED + r).split(XV, E)):
        # outer: every config
        fold_models = {}
        for c in CONFIGS:
            m = fit(c, XV[tr], T[tr], E[tr]); fold_models[name(c)] = m
            outer_c[name(c)].append(cidx(T[te], E[te], lp(m, XV[te]))); outer_ng[name(c)].append(m["n_genes"])
        # inner 3-fold selection on the outer training set
        inner = {name(c): [] for c in CONFIGS}; inner_ng = {name(c): [] for c in CONFIGS}
        for itr, ite in StratifiedKFold(3, shuffle=True, random_state=SEED + 100 * r + f).split(XV[tr], E[tr]):
            a, b_ = tr[itr], tr[ite]
            for c in CONFIGS:
                m = fit(c, XV[a], T[a], E[a]); inner[name(c)].append(cidx(T[b_], E[b_], lp(m, XV[b_]))); inner_ng[name(c)].append(m["n_genes"])
        pick = choose({k: np.mean(v) for k, v in inner.items()}, {k: np.mean(v) for k, v in inner_ng.items()})
        nested.append({"repeat": r, "fold": f, "picked": pick, "outer_C": outer_c[pick][-1]})
    print(f"repeat {r+1}/10 done, {time.time()-t0:.0f}s", flush=True)

mean_c = {k: float(np.mean(v)) for k, v in outer_c.items()}
ng = {k: float(np.mean(v)) for k, v in outer_ng.items()}
chosen = choose(mean_c, ng)
table = pd.DataFrame({"config": list(mean_c), "mean_outer_C": list(mean_c.values()),
                      "sd_outer_C": [float(np.std(outer_c[k], ddof=1)) for k in mean_c], "mean_n_genes": [ng[k] for k in mean_c]}).sort_values("mean_outer_C", ascending=False)
table.to_csv(OUT / "selection_table.csv", index=False)
nc = np.array([n["outer_C"] for n in nested])
internal = {"nested_mean_C": float(nc.mean()), "nested_sd_C": float(nc.std(ddof=1)),
            "nested_2.5_97.5_pct": [float(np.percentile(nc, 2.5)), float(np.percentile(nc, 97.5))],
            "repeat_means_sd": float(pd.DataFrame(nested).groupby("repeat").outer_C.mean().std(ddof=1)),
            "inner_picks": pd.Series([n["picked"] for n in nested]).value_counts().to_dict()}

# ---- refit chosen config on all 130 and lock
cfg = next(c for c in CONFIGS if name(c) == chosen)
M = fit(cfg, XV, T, E)
lp_dev = lp(M, XV); thr = float(np.median(lp_dev))
genes = GENES[M["idx"]]
lock = pd.DataFrame({"gene": genes, "dev_mean": M["mu"], "dev_sd": M["sd"], "weight": M["w"]})
if cfg[0] == "C2": lock["pc1_loading"] = M["load"]
lock.to_csv(OUT / "model2_locked_weights.csv", index=False)
meta = {"model": "Model 2", "config": chosen, "family": cfg[0], "k_top_variance": int(cfg[1]), "penalizer": cfg[2],
        "n_genes_nonzero": int((np.abs(M["w"]) > 0).sum()), "dev_median_threshold": thr,
        "score": "sum over genes of weight * (expression - dev_mean)/dev_sd  (external cohorts: within-cohort z-score per pre-registration)",
        "dev_apparent_C": float(cidx(T, E, lp_dev)), "internal_estimate": internal, "seed": SEED,
        "software": "scikit-survival (penalty on lifelines scale)"}
if cfg[0] == "C2": meta["pc1_cox_coefficient"] = float(M["cox"])
json.dump(meta, open(OUT / "model2_locked_meta.json", "w"), indent=2)
with open(OUT / "SHA256SUMS", "w") as fh:
    for f in ["model2_locked_weights.csv", "model2_locked_meta.json", "selection_table.csv"]:
        fh.write(hashlib.sha256(open(OUT / f, "rb").read()).hexdigest() + "  " + f + "\n")
pd.DataFrame(nested).to_csv(OUT / "nested_outer_folds.csv", index=False)
print(table.to_string(index=False)); print("CHOSEN:", chosen); print(json.dumps(internal, indent=1)); print(f"total {time.time()-t0:.0f}s")

# ---- reproducibility check against the locked files (never overwritten)
L = pd.read_csv(MODELS / "model2_locked" / "model2_locked_weights.csv")
assert list(L.gene) == list(lock.gene), "Model 2 gene list differs from the lock"
dmax = float(np.abs(L.weight.values - lock.weight.values).max())
print(f"max |weight - locked weight| = {dmax:.2e}")
assert dmax < 1e-8, "Model 2 weights not reproduced"
LT = pd.read_csv(MODELS / "model2_locked" / "selection_table.csv").set_index("config")
assert np.allclose(LT.loc[table.config, "mean_outer_C"].values, table.mean_outer_C.values, atol=1e-10), "selection table differs"
print("Model 2 lock reproduced exactly.")
