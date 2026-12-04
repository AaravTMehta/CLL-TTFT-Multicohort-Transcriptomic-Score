"""Small, dependency-light Cox tools with cohort strata (each cohort keeps its own baseline hazard,
which matters because time origins and follow-up differ between cohorts).

- stratified ridge Cox (Breslow ties), fitted by L-BFGS; penalty = pen * 0.5 * ||b||^2 on the
  mean partial log-likelihood scale (equal to lifelines' penalizer for l1_ratio = 0
  when features are standardised, as everywhere in this repository — lifelines standardises internally)
- stratified univariate score statistics for all genes at once (supervised screening)
"""
import numpy as np
from scipy.optimize import minimize


def _prep(time, event, strata):
    time, event, strata = np.asarray(time, float), np.asarray(event, bool), np.asarray(strata)
    groups = []
    for s in np.unique(strata):
        idx = np.where(strata == s)[0]
        idx = idx[np.argsort(-time[idx], kind="stable")]      # descending time: risk set = prefix
        groups.append((idx, event[idx], time[idx]))
    return groups


def _negloglik(b, X, groups, pen, n):
    eta = X @ b
    ll, grad = 0.0, np.zeros_like(b)
    for idx, ev, t in groups:
        e = eta[idx]; m = e.max(); w = np.exp(e - m)
        cw = np.cumsum(w); cwx = np.cumsum(w[:, None] * X[idx], axis=0)
        # Breslow: for tied times use the risk set at the last position with that time
        last = np.searchsorted(-t, -t, side="right") - 1
        d = np.where(ev)[0]
        ll += (e[d] - (np.log(cw[last[d]]) + m)).sum()
        grad += X[idx][d].sum(0) - (cwx[last[d]] / cw[last[d]][:, None]).sum(0)
    f = -ll / n + 0.5 * pen * b @ b
    g = -grad / n + pen * b
    return f, g


def ridge_cox_strat(X, time, event, strata, pen=1.0):
    X = np.asarray(X, float); n = len(time)
    groups = _prep(time, event, strata)
    r = minimize(_negloglik, np.zeros(X.shape[1]), args=(X, groups, pen, n), jac=True,
                 method="L-BFGS-B", options={"maxiter": 500})
    return r.x


def univariate_score(X, time, event, strata):
    """Score-test z for each column at beta = 0, stratified. Positive = higher value, higher hazard."""
    X = np.asarray(X, float)
    U = np.zeros(X.shape[1]); V = np.zeros(X.shape[1])
    for idx, ev, t in _prep(time, event, strata):
        Xs = X[idx]; k = np.arange(1, len(idx) + 1)
        last = np.searchsorted(-t, -t, side="right") - 1
        c1 = np.cumsum(Xs, 0); c2 = np.cumsum(Xs ** 2, 0)
        d = np.where(ev)[0]; L = last[d]; nr = k[L][:, None]
        mean = c1[L] / nr; var = c2[L] / nr - mean ** 2
        U += (Xs[d] - mean).sum(0); V += var.sum(0)
    return U / np.sqrt(np.maximum(V, 1e-12))
