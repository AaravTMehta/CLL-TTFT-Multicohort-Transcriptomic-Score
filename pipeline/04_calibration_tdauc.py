"""Step 04 — WP4 calibration slope and time-dependent AUC for locked Model 1 in GSE22762 (pre-registered,
OSF u5fsh). Rebuilt Dec 4, 2026 (original Dec 2 script lost; recorded: slope 2.58, Wald CI 1.48-3.69,
bootstrap CI 1.68-4.06, p vs 1 = 0.005; td-AUC 0.775 / 0.773 / 0.788 at 1 / 2 / 3 y).

Calibration slope: Cox regression of external TTFT on the locked linear predictor (development scaler).
Wald CI and p-value for slope = 1; percentile bootstrap CI (5,000 resamples, seed 20261202).
td-AUC: cumulative/dynamic AUC (IPCW, scikit-survival) at 1, 2, 3 years, only horizons with >= 10 events;
bootstrap percentile CIs (5,000, same seed). Absolute-risk calibration not attempted (pre-registered:
time origins differ between cohorts).
"""
import warnings
import numpy as np
from scipy import stats
from lifelines import CoxPHFitter
from sksurv.metrics import cumulative_dynamic_auc
from sksurv.util import Surv
from cllttft.paths import write_json
from cllttft.inputs import require
from cllttft.microarray import load_cohort
from cllttft.models import model1, score

warnings.filterwarnings("ignore")
require("gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv")
SEED, B = 20261202, 5000
X, y = load_cohort("gse22762")
lp = score(X, model1(), mode="dev")[0].values
T, E = y.time_years.values, y.event.values.astype(int)


def slope(t, e, s):
    import pandas as pd
    f = CoxPHFitter().fit(pd.DataFrame({"lp": s, "t": t, "e": e}), "t", "e")
    return float(f.params_["lp"]), float(f.standard_errors_["lp"])


b, se = slope(T, E, lp)
rng = np.random.default_rng(SEED)
idx = [rng.integers(0, len(T), len(T)) for _ in range(B)]
bs = [slope(T[i], E[i], lp[i])[0] for i in idx]
out = {"n": int(len(T)), "events": int(E.sum()),
       "calibration_slope": {"estimate": b, "wald_ci": [b - 1.96 * se, b + 1.96 * se],
                             "bootstrap_ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                             "p_vs_1": float(2 * stats.norm.sf(abs(b - 1) / se))}}
y_s = Surv.from_arrays(E.astype(bool), T)
td = {}
for h in (1.0, 2.0, 3.0):
    n_ev = int(((T <= h) & (E == 1)).sum())
    if n_ev < 10:
        continue
    auc = float(cumulative_dynamic_auc(y_s, y_s, lp, [h])[0][0])
    boots = []
    for i in idx:
        try:
            yi = y_s[i]
            boots.append(float(cumulative_dynamic_auc(yi, yi, lp[i], [h])[0][0]))
        except ValueError:
            pass
    td[f"{h:g}y"] = {"events_before": n_ev, "auc": auc, "ci": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
                     "n_valid_boot": len(boots)}
out["td_auc"] = td
print(out)
write_json("04_calibration_tdauc", "calibration_tdauc.json", out)
