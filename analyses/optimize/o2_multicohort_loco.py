"""O2 — Multicohort expression model for TTFT, honest performance by nested leave-one-cohort-out (LOCO).

Training data = every cohort except the held-out one, pooled (genes z-scored within cohort; Cox strata =
cohort). Candidate configurations are fixed below BEFORE any run. For each held-out cohort:
  inner step: LOCO among the training cohorts picks the configuration with the best mean inner C
              (ties within 0.005 -> fewer genes);
  outer step: refit that configuration on all training cohorts and score the held-out cohort once.
The held-out cohort's outcomes never influence gene choice, weights or configuration.
Also reported (transparency, NOT the headline): every configuration's plain outer-LOCO C.

Usage: python o2_multicohort_loco.py [--microarray-only]
"""
import json, sys, time, argparse
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
from expr_data import load_all  # noqa: E402
from coxlib import ridge_cox_strat, univariate_score  # noqa: E402
from cv_utils import cidx  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--microarray-only", action="store_true"); a = ap.parse_args()
DATA, clin, GENES = load_all(include_cllmap=not a.microarray_only)
COHORTS = list(DATA)
print("cohorts:", {k: (v[0].shape[0], int(v[1].event.sum())) for k, v in DATA.items()}, "common genes:", len(GENES))

# ---- candidate configurations (fixed) ----
CONFIGS = []
for k in (50, 200, 1000):
    for pen in (0.1, 1.0, 10.0):
        CONFIGS.append(("uni", k, pen))          # supervised screen: top-k |stratified score z|, ridge
for k in (200, 2000):
    for pen in (1.0, 10.0):
        CONFIGS.append(("all", k, pen))          # unsupervised: top-k by average within-cohort variance rank
for npc in (3, 10):
    CONFIGS.append(("pca", npc, 0.1))            # PCA on top-2000 variance genes, Cox on first npc PCs
CONFIGS.append(("ens", 0, 0))                    # mean of z-scored risks of uni_200_1, all_2000_10, pca_10
NAME = lambda c: f"{c[0]}_{c[1]}_p{c[2]:g}"

# average within-cohort variance rank uses RAW (pre-z) variance; recomputed per training set
from expr_data import cllmap_expression  # noqa: E402,F401  (cache already filled by load_all)
RAWVAR = {}
from common import load_cohort  # noqa: E402
for name in COHORTS:
    if name.startswith("GSE"):
        X, _ = load_cohort(name.lower()); RAWVAR[name] = X.reindex(columns=GENES).var()
    else:
        Xc = pd.read_parquet(Path(__import__("common").DATA) / "_cache_cllmap_log2tpm.parquet")
        ids = DATA[name][0].index; RAWVAR[name] = Xc.loc[ids, GENES].var()


def stack(names):
    Z = np.vstack([DATA[n][0].values for n in names])
    T = np.concatenate([DATA[n][1].time_years.values for n in names])
    E = np.concatenate([DATA[n][1].event.values for n in names])
    S = np.concatenate([[i] * len(DATA[n][1]) for i, n in enumerate(names)])
    return Z, T, E, S


def var_rank(names):
    r = pd.concat([RAWVAR[n].rank(ascending=False) for n in names], axis=1).mean(1)
    return np.argsort(r.values, kind="stable")


def fit(cfg, names):
    """Returns a function Z_new -> risk."""
    fam, k, pen = cfg
    Z, T, E, S = stack(names)
    if fam == "uni":
        u = univariate_score(Z, T, E, S); idx = np.argsort(-np.abs(u), kind="stable")[:k]
        b = ridge_cox_strat(Z[:, idx], T, E, S, pen)
        return lambda Zn: Zn[:, idx] @ b
    if fam == "all":
        idx = var_rank(names)[:k]
        b = ridge_cox_strat(Z[:, idx], T, E, S, pen)
        return lambda Zn: Zn[:, idx] @ b
    if fam == "pca":
        idx = var_rank(names)[:2000]
        _, _, Vt = np.linalg.svd(Z[:, idx], full_matrices=False); L = Vt[:k].T
        P = Z[:, idx] @ L; sd = P.std(0)
        b = ridge_cox_strat(P / sd, T, E, S, pen)
        return lambda Zn: (Zn[:, idx] @ L / sd) @ b
    if fam == "ens":
        parts = [fit(("uni", 200, 1.0), names), fit(("all", 2000, 10.0), names), fit(("pca", 10, 0.1), names)]
        ref = [p(Z) for p in parts]; mu = [r.mean() for r in ref]; sd = [r.std() for r in ref]
        return lambda Zn: sum((p(Zn) - m) / s for p, m, s in zip(parts, mu, sd))
    raise ValueError(fam)


def loco_scores(cfg, names):
    """Plain LOCO within `names`: returns {held: C}."""
    out = {}
    for h in names:
        f = fit(cfg, [n for n in names if n != h])
        out[h] = cidx(DATA[h][1].time_years.values, DATA[h][1].event.values, f(DATA[h][0].values))
    return out


def ngenes(c):
    return {"uni": c[1], "all": c[1], "pca": 2000, "ens": 2200}[c[0]]


t0 = time.time()
plain = {NAME(c): loco_scores(c, COHORTS) for c in CONFIGS}
print(f"plain LOCO done ({time.time() - t0:.0f}s)")
nested = {}
for h in COHORTS:
    train = [n for n in COHORTS if n != h]
    if len(train) < 2:
        continue  # nested selection needs >= 2 training cohorts (microarray-only dry run)
    inner = {NAME(c): float(np.mean(list(loco_scores(c, train).values()))) if len(train) > 1 else np.nan for c in CONFIGS}
    best = max(inner.values())
    cands = [c for c in CONFIGS if inner[NAME(c)] >= best - 0.005]
    chosen = min(cands, key=ngenes)
    f = fit(chosen, train)
    risk = f(DATA[h][0].values)
    C = cidx(DATA[h][1].time_years.values, DATA[h][1].event.values, risk)
    # bootstrap CI for the held-out C
    rng = np.random.default_rng(20261204); T_, E_ = DATA[h][1].time_years.values, DATA[h][1].event.values
    bs = [cidx(T_[i], E_[i], risk[i]) for i in (rng.integers(0, len(T_), len(T_)) for _ in range(1000))]
    nested[h] = dict(chosen=NAME(chosen), inner_best=best, C=C, ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                     n=int(len(T_)), events=int(E_.sum()))
    pd.Series(risk, index=DATA[h][0].index, name="risk").to_csv(HERE.parent / "results" / f"o2_heldout_risk_{h}.csv")
    print(f"held-out {h:14s} chose {NAME(chosen):14s} C {C:.3f} ({nested[h]['ci'][0]:.3f}-{nested[h]['ci'][1]:.3f})")

tbl = pd.DataFrame(plain).T; tbl["mean"] = tbl.mean(1)
print(tbl.round(3).sort_values("mean", ascending=False).to_string())
tag = "_microarray" if a.microarray_only else ""
(HERE.parent / "results" / f"o2_multicohort_loco{tag}.json").write_text(json.dumps(
    {"cohorts": {k: [int(v[0].shape[0]), int(v[1].event.sum())] for k, v in DATA.items()}, "common_genes": len(GENES),
     "configs": [NAME(c) for c in CONFIGS], "nested_loco": nested, "plain_loco": plain, "runtime_s": time.time() - t0}, indent=2))
