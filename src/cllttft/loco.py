"""Multicohort model family and (nested) leave-one-cohort-out validation, shared by steps 11, 14 and 15.

Candidate configurations (fixed Dec 4, 2026, before any multicohort run):
  uni_k_p : top-k genes by |stratified univariate score z| (supervised screen), stratified ridge Cox, penalizer p
  all_k_p : top-k genes by average within-cohort variance rank (unsupervised), stratified ridge Cox
  pca_k   : PCA on the top-2000 variance genes, stratified Cox on the first k PCs (penalizer 0.1)
  ens     : mean of z-scored risks of uni_200_p1, all_2000_p10, pca_10
Nested rule: inner LOCO among training cohorts; best mean inner C; within 0.005 -> fewer genes.
"""
import numpy as np
import pandas as pd
from .cox import ridge_cox_strat, univariate_score
from .metrics import cindex, bootstrap_cindex

CONFIGS = ([("uni", k, p) for k in (50, 200, 1000) for p in (0.1, 1.0, 10.0)]
           + [("all", k, p) for k in (200, 2000) for p in (1.0, 10.0)]
           + [("pca", n, 0.1) for n in (3, 10)] + [("ens", 0, 0)])


def name(c):
    return f"{c[0]}_{c[1]}_p{c[2]:g}"


def n_genes(c):
    return {"uni": c[1], "all": c[1], "pca": 2000, "ens": 2200}[c[0]]


class MultiCohort:
    """data[cohort] = (Z patients x genes, y[time_years, event]); rawvar[cohort] = per-gene raw variance (same genes)."""

    def __init__(self, data, rawvar):
        self.data, self.rawvar = data, rawvar
        self.cohorts = list(data)

    def stack(self, names):
        Z = np.vstack([self.data[n][0].values for n in names])
        T = np.concatenate([self.data[n][1].time_years.values for n in names])
        E = np.concatenate([self.data[n][1].event.values for n in names])
        S = np.concatenate([[i] * len(self.data[n][1]) for i, n in enumerate(names)])
        return Z, T, E, S

    def var_rank(self, names):
        r = pd.concat([self.rawvar[n].rank(ascending=False) for n in names], axis=1).mean(1)
        return np.argsort(r.values, kind="stable")

    def fit(self, cfg, names):
        """Fit configuration on the pooled training cohorts; returns a function Z_new -> risk."""
        fam, k, pen = cfg
        Z, T, E, S = self.stack(names)
        if fam == "uni":
            idx = np.argsort(-np.abs(univariate_score(Z, T, E, S)), kind="stable")[:k]
            b = ridge_cox_strat(Z[:, idx], T, E, S, pen)
            return lambda Zn: Zn[:, idx] @ b
        if fam == "all":
            idx = self.var_rank(names)[:k]
            b = ridge_cox_strat(Z[:, idx], T, E, S, pen)
            return lambda Zn: Zn[:, idx] @ b
        if fam == "pca":
            idx = self.var_rank(names)[:2000]
            _, _, Vt = np.linalg.svd(Z[:, idx], full_matrices=False); L = Vt[:k].T
            P = Z[:, idx] @ L; sd = P.std(0)
            b = ridge_cox_strat(P / sd, T, E, S, pen)
            return lambda Zn: (Zn[:, idx] @ L / sd) @ b
        if fam == "ens":
            parts = [self.fit(("uni", 200, 1.0), names), self.fit(("all", 2000, 10.0), names), self.fit(("pca", 10, 0.1), names)]
            ref = [p(Z) for p in parts]; mu = [r.mean() for r in ref]; sd = [r.std() for r in ref]
            return lambda Zn: sum((p(Zn) - m) / s for p, m, s in zip(parts, mu, sd))
        raise ValueError(fam)

    def c_of(self, h, risk):
        y = self.data[h][1]
        return cindex(y.time_years.values, y.event.values, risk)

    def loco_scores(self, cfg, names=None):
        """Plain LOCO within `names`: {held-out cohort: C}."""
        names = names or self.cohorts
        return {h: self.c_of(h, self.fit(cfg, [n for n in names if n != h])(self.data[h][0].values)) for h in names}

    def nested(self, h, configs=CONFIGS, boot_seed=20261204, n_boot=1000):
        """Nested LOCO for held-out cohort h. Returns (summary dict, held-out risk Series)."""
        train = [n for n in self.cohorts if n != h]
        inner = {name(c): float(np.mean(list(self.loco_scores(c, train).values()))) for c in configs}
        best = max(inner.values())
        chosen = min([c for c in configs if inner[name(c)] >= best - 0.005], key=n_genes)
        risk = self.fit(chosen, train)(self.data[h][0].values)
        y = self.data[h][1]
        C = self.c_of(h, risk)
        rng = np.random.default_rng(boot_seed); T_, E_ = y.time_years.values, y.event.values
        bs = [cindex(T_[i], E_[i], risk[i]) for i in (rng.integers(0, len(T_), len(T_)) for _ in range(n_boot))]
        out = dict(chosen=name(chosen), inner_best=best, C=C, ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                   n=int(len(T_)), events=int(E_.sum()))
        return out, pd.Series(risk, index=self.data[h][0].index, name="risk")
