"""Step 17 — Calibration slope, time-dependent AUC and Kaplan-Meier curves for the multicohort score in each
held-out cohort (post hoc). Uses step 11's nested-LOCO held-out risks (each cohort scored by a model that never
saw its outcomes). Same methods as the registered WP4 (step 04), applied to all four cohorts.

Calibration slope: Cox regression of TTFT on the held-out linear predictor (1 = well scaled; < 1 = predictions
too extreme; > 1 = too compressed). Wald CI and p vs 1; percentile bootstrap CI.
td-AUC: cumulative/dynamic AUC (IPCW) at 1, 2, 3, 5 years, reported only where >= 10 events occurred before
the horizon AND >= 10 patients were still event-free and under follow-up after it. (The second condition was added
after a first run gave AUC = 1.000 at 5 y in GSE22762, where few patients remained untreated; both runs are
described in docs/ANALYSIS_MAP.md.) Bootstrap: 1,000 resamples, seed 20261204.
KM: tertiles of the held-out score within each cohort (cut points from the score only), log-rank test.
Absolute-risk calibration is not attempted (time origins differ between cohorts).
"""
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from lifelines.plotting import add_at_risk_counts
from sksurv.metrics import cumulative_dynamic_auc
from sksurv.util import Surv
from cllttft.paths import RESULTS, step_dir, write_json
from cllttft.harmonize import COHORTS
from cllttft.microarray import load_cohort
from cllttft.cllmap import cohort
from cllttft.plotting import plt, save

warnings.filterwarnings("ignore")
B, SEED, HORIZONS = 1000, 20261204, (1.0, 2.0, 3.0, 5.0)
from cllttft import cli  # noqa: E402
A = cli.parse()
OUT = step_dir("17_heldout_calibration_tdauc" + A.sfx)
clin = cohort()
surv = {"GSE39671": load_cohort("gse39671")[1], "GSE22762": load_cohort("gse22762")[1],
        "CLLMAP_ICGC": clin[clin.cohort == "ICGC"][["time_years", "event"]],
        "CLLMAP_DFCI": clin[clin.cohort == "DFCI"][["time_years", "event"]]}
LABEL = {"GSE39671": "GSE39671 (n 130)", "GSE22762": "GSE22762 (n 70)", "CLLMAP_ICGC": "CLL-map ICGC (n 240)", "CLLMAP_DFCI": "CLL-map DFCI (n 95)"}


def slope(t, e, s):
    f = CoxPHFitter().fit(pd.DataFrame({"lp": s, "t": t, "e": e}), "t", "e")
    return float(f.params_["lp"]), float(f.standard_errors_["lp"])


out = {}
fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.4), sharey=True)
axs = axs.ravel()
for ax, h in zip(axs, COHORTS):
    risk = pd.read_csv(RESULTS / ("11_multicohort_loco" + A.sfx) / f"heldout_risk_{h}.csv", index_col=0).risk
    y = surv[h].loc[risk.index]
    T, E, s = y.time_years.values, y.event.values.astype(int), risk.values
    rng = np.random.default_rng(SEED)
    idx = [rng.integers(0, len(T), len(T)) for _ in range(B)]
    b, se = slope(T, E, s)
    bs = [slope(T[i], E[i], s[i])[0] for i in idx]
    res = {"n": int(len(T)), "events": int(E.sum()),
           "calibration_slope": {"estimate": b, "wald_ci": [b - 1.96 * se, b + 1.96 * se],
                                 "bootstrap_ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                                 "p_vs_1": float(2 * stats.norm.sf(abs(b - 1) / se))}, "td_auc": {}}
    ys = Surv.from_arrays(E.astype(bool), T)
    for hz in HORIZONS:
        n_ev = int(((T <= hz) & (E == 1)).sum())
        n_ctrl = int((T > hz).sum())
        if n_ev < 10 or n_ctrl < 10:
            res["td_auc"][f"{hz:g}y"] = {"events_before": n_ev, "event_free_after": n_ctrl, "auc": None, "reason": "fewer than 10 events or controls"}
            continue
        auc = float(cumulative_dynamic_auc(ys, ys, s, [hz])[0][0])
        boots = []
        for i in idx:
            try:
                boots.append(float(cumulative_dynamic_auc(ys[i], ys[i], s[i], [hz])[0][0]))
            except ValueError:
                pass
        res["td_auc"][f"{hz:g}y"] = {"events_before": n_ev, "event_free_after": n_ctrl, "auc": auc, "n_valid_boot": len(boots),
                                     "ci": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]}
    tert = pd.qcut(s, 3, labels=["Low", "Intermediate", "High"])
    res["km_logrank_p"] = float(multivariate_logrank_test(T, tert, E).p_value)
    kmfs = []
    for lab, col in (("Low", "#2b6cb0"), ("Intermediate", "#718096"), ("High", "#c53030")):
        m = np.asarray(tert == lab)
        kmf = KaplanMeierFitter().fit(T[m], E[m], label=f"{lab} tertile")
        kmf.plot_survival_function(ax=ax, ci_show=False, color=col, legend=False)
        kmfs.append(kmf)
    ax.set_xlim(0, 12)  # set before the at-risk table, which is placed at the current ticks (see step 28)
    add_at_risk_counts(*kmfs, ax=ax, rows_to_show=["At risk"], fontsize=6)
    ax.set_title(f"{LABEL[h].split(' (')[0]} (n {len(T)}; {int((np.asarray(T) > 0).sum())} with follow-up)  log-rank p = {res['km_logrank_p']:.1e}", fontsize=7); ax.set_xlabel("Years from sample")
    out[h] = res
    print(f"{h:12s} slope {b:.2f} ({res['calibration_slope']['bootstrap_ci'][0]:.2f}-{res['calibration_slope']['bootstrap_ci'][1]:.2f}); "
          + "  ".join(f"AUC{k} {v['auc']:.3f}" if v["auc"] is not None else f"AUC{k} n/a" for k, v in res["td_auc"].items()) + f"; KM p {res['km_logrank_p']:.1e}")
axs[0].set_ylabel("Treatment-free probability"); axs[2].set_ylabel("Treatment-free probability")
h_, l_ = axs[0].get_legend_handles_labels()
fig.legend(h_, l_, loc="upper center", ncol=3, frameon=False, fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(OUT / "km_heldout_by_cohort.png", dpi=300, bbox_inches="tight", metadata={"Software": None}); plt.close(fig)
write_json("17_heldout_calibration_tdauc" + A.sfx, "heldout_calibration_tdauc.json", out)
