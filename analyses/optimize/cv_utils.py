"""Shared cross-validation helpers for the model-optimization analyses."""
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv


def cidx(time, event, risk):
    return concordance_index_censored(np.asarray(event, bool), np.asarray(time, float), np.asarray(risk, float))[0]


def ridge_cox(Z, time, event, pen=0.1):
    """Ridge Cox on standardised features. pen on lifelines' (mean log-likelihood) scale."""
    m = CoxPHSurvivalAnalysis(alpha=pen * len(time), ties="efron")
    m.fit(np.asarray(Z, float), Surv.from_arrays(np.asarray(event, bool), np.asarray(time, float)))
    return m.coef_


def repeated_cv(fit_predict, n, strata, time, event, repeats=10, folds=5, seed=20261204):
    """fit_predict(train_idx, test_idx) -> risk for test_idx. Returns per-fold Cs and pooled OOF C per repeat."""
    fold_c, rep_c = [], []
    for r in range(repeats):
        skf = StratifiedKFold(folds, shuffle=True, random_state=seed + r)
        oof = np.zeros(n)
        for tr, te in skf.split(np.zeros(n), strata):
            risk = fit_predict(tr, te)
            oof[te] = (risk - risk.mean()) / (risk.std() + 1e-12)
            fold_c.append(cidx(time[te], event[te], risk))
        rep_c.append(cidx(time, event, oof))
    return dict(fold_mean=float(np.mean(fold_c)), fold_sd=float(np.std(fold_c)),
                oof_mean=float(np.mean(rep_c)), oof_sd=float(np.std(rep_c)), oof_by_repeat=[float(x) for x in rep_c])


def standardise(train, test):
    mu, sd = train.mean(0), train.std(0)
    sd = np.where(sd == 0, 1, sd)
    return (train - mu) / sd, (test - mu) / sd


def impute_train_median(train, test):
    med = np.nanmedian(train, axis=0)
    med = np.where(np.isnan(med), 0, med)
    tr, te = train.copy(), test.copy()
    for j in range(train.shape[1]):
        tr[np.isnan(tr[:, j]), j] = med[j]
        te[np.isnan(te[:, j]), j] = med[j]
    return tr, te
