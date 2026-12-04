"""Discrimination metrics."""
import numpy as np
from sksurv.metrics import concordance_index_censored


def cindex(time, event, risk):
    """Harrell's C; higher risk = earlier event. Ties in risk count 0.5 (scikit-survival convention)."""
    return concordance_index_censored(np.asarray(event, bool), np.asarray(time, float), np.asarray(risk, float))[0]


def cindex_lifelines(time, event, risk):
    """Harrell's C via lifelines (used by the pre-registered WP analyses and the June 2026 pipeline).
    Differs from cindex() only in how pairs tied on time are counted; differences are in the 4th decimal."""
    from lifelines.utils import concordance_index
    return concordance_index(np.asarray(time, float), -np.asarray(risk, float), np.asarray(event))


def bootstrap_cindex(time, event, risk, n=1000, seed=20261204):
    """Percentile 95% CI from patient-level bootstrap resamples. Returns (lo, hi)."""
    time, event, risk = map(np.asarray, (time, event, risk))
    rng = np.random.default_rng(seed)
    bs = [cindex(time[i], event[i], risk[i]) for i in (rng.integers(0, len(time), len(time)) for _ in range(n))]
    return float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def pair_counts(time, event, risk):
    """(concordant, discordant, tied-in-risk) comparable-pair counts for Harrell's C."""
    return np.array(concordance_index_censored(np.asarray(event, bool), np.asarray(time, float), np.asarray(risk, float))[1:4], float)


def cindex_stratified(time, event, risk, strata):
    """Harrell's C over pairs within the same stratum (e.g. cohort), pooled across strata."""
    time, event, risk, strata = map(np.asarray, (time, event, risk, strata))
    tot = sum(pair_counts(time[strata == s], event[strata == s], risk[strata == s]) for s in np.unique(strata))
    return (tot[0] + 0.5 * tot[2]) / tot.sum()
