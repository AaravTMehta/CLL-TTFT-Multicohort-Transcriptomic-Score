"""The stratified ridge Cox fitter must agree with lifelines (no patient data needed)."""
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from cllttft.cox import ridge_cox_strat, univariate_score


def _sim(n=300, p=5, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p)); beta = np.linspace(-0.8, 0.8, p)
    T = rng.exponential(np.exp(-X @ beta)); C = rng.exponential(2.0, n)
    X = (X - X.mean(0)) / X.std(0, ddof=1)   # lifelines penalises on its internally standardised scale;
    return X, np.minimum(T, C), (T <= C).astype(int)  # all models in this repo are fitted on standardised genes


def test_ridge_matches_lifelines_unstratified():
    X, t, e = _sim()
    b = ridge_cox_strat(X, t, e, np.zeros(len(t)), pen=0.5)
    df = pd.DataFrame(X, columns=[f"x{i}" for i in range(X.shape[1])]).assign(t=t, e=e)
    ref = CoxPHFitter(penalizer=0.5, l1_ratio=0.0).fit(df, "t", "e").params_.values
    assert np.abs(b - ref).max() < 1e-4   # continuous times: Breslow = Efron


def test_ridge_matches_lifelines_stratified():
    X, t, e = _sim(seed=1); s = np.repeat([0, 1, 2], 100)
    b = ridge_cox_strat(X, t, e, s, pen=0.1)
    df = pd.DataFrame(X, columns=[f"x{i}" for i in range(X.shape[1])]).assign(t=t, e=e, s=s)
    ref = CoxPHFitter(penalizer=0.1, l1_ratio=0.0).fit(df, "t", "e", strata=["s"]).params_.values
    assert np.abs(b - ref).max() < 1e-4


def test_univariate_score_sign():
    X, t, e = _sim()
    z = univariate_score(X, t, e, np.zeros(len(t)))
    assert z[0] < -3 and z[-1] > 3
