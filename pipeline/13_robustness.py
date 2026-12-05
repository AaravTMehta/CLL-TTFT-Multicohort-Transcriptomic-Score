"""Step 13 — Robustness of the held-out expression score in CLL-map (uses step 11 nested-LOCO held-out risks only:
ICGC scored by a model trained on GSE39671 + GSE22762 + DFCI, and DFCI by one trained on the other three).

Checks:
 1. C within M-CLL and within U-CLL (is it more than an IGHV surrogate?)
 2. Multivariable Cox: score (per SD, z-scored within cohort) + IGHV + TP53 + ATM + tri12 + del13q + NOTCH1 + SF3B1
    + age + sex (+ time from diagnosis to sample in the subset that has it), stratified by cohort
 3. Correlation of score with time from diagnosis to sample
 4. Time-dependent AUC at 2 and 5 years (cumulative/dynamic, IPCW) and Kaplan-Meier by tertile (cut points
    = tertiles WITHIN each held-out cohort, no outcome used), log-rank test
"""
import json
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from sksurv.metrics import cumulative_dynamic_auc
from sksurv.util import Surv
from cllttft.plotting import plt, save
from cllttft.paths import RESULTS, step_dir, write_json
from cllttft.cllmap import cohort
from cllttft.metrics import cindex as cidx

from cllttft import cli  # noqa: E402
A = cli.parse()
SRC = RESULTS / ("11_multicohort_loco" + A.sfx)   # held-out risks written by step 11
FIG = step_dir("13_robustness" + A.sfx)
c = cohort()
r = pd.concat([pd.read_csv(SRC / f"heldout_risk_CLLMAP_{k}.csv", index_col=0).risk for k in ("ICGC", "DFCI")])
c["score"] = r.reindex(c.index)
c["score_z"] = c.groupby("cohort").score.transform(lambda s: (s - s.mean()) / s.std())
c["yrs_dx_to_samp"] = -c.days_samp_to_diagnosis / 365.25
out = {}

# 1 within IGHV strata
for lab in ("mutated", "unmutated"):
    d = c[c.IGHV_mut == lab]
    out[f"C_within_{lab}"] = {"n": len(d), "events": int(d.event.sum()), "C": cidx(d.time_years, d.event, d.score_z),
                              "by_cohort": {k: cidx(g.time_years, g.event, g.score_z) for k, g in d.groupby("cohort")}}
out["C_overall"] = {k: cidx(g.time_years, g.event, g.score_z) for k, g in c.groupby("cohort")}
out["C_pooled"] = cidx(c.time_years, c.event, c.score_z)

# 2 multivariable Cox
cov = ["score_z", "U_CLL", "TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut", "age", "male"]
d = c[cov + ["time_years", "event", "cohort"]].dropna()
cph = CoxPHFitter().fit(d, "time_years", "event", strata=["cohort"])
s = cph.summary
out["cox_multivariable"] = {"n": len(d), "events": int(d.event.sum()),
                            "rows": {k: {"HR": float(s.loc[k, "exp(coef)"]), "lo": float(s.loc[k, "exp(coef) lower 95%"]),
                                         "hi": float(s.loc[k, "exp(coef) upper 95%"]), "p": float(s.loc[k, "p"])} for k in cov}}
d2 = c[cov + ["yrs_dx_to_samp", "time_years", "event", "cohort"]].dropna()
s2 = CoxPHFitter().fit(d2, "time_years", "event", strata=["cohort"]).summary
out["cox_plus_time_from_dx"] = {"n": len(d2), "events": int(d2.event.sum()),
                                "score_HR": float(s2.loc["score_z", "exp(coef)"]), "score_lo": float(s2.loc["score_z", "exp(coef) lower 95%"]),
                                "score_hi": float(s2.loc["score_z", "exp(coef) upper 95%"]), "score_p": float(s2.loc["score_z", "p"]),
                                "dx_HR": float(s2.loc["yrs_dx_to_samp", "exp(coef)"]), "dx_p": float(s2.loc["yrs_dx_to_samp", "p"])}
# 3 correlation with time from diagnosis
dd = c.dropna(subset=["yrs_dx_to_samp"])
out["spearman_score_vs_yrs_dx"] = {"n": len(dd), "rho": float(dd[["score_z", "yrs_dx_to_samp"]].corr("spearman").iloc[0, 1])}

# 4 td-AUC + KM
y = Surv.from_arrays(c.event.astype(bool), c.time_years)
times = [t for t in (2.0, 5.0) if t < c.time_years[c.event == 1].max()]
auc, mean_auc = cumulative_dynamic_auc(y, y, c.score_z.values, times)
out["td_auc"] = {f"{t:g}y": float(a) for t, a in zip(times, auc)}
c["tertile"] = c.groupby("cohort").score_z.transform(lambda s: pd.qcut(s, 3, labels=False)).map({0: "Low", 1: "Intermediate", 2: "High"})
lr = multivariate_logrank_test(c.time_years, c.tertile, c.event)
out["km_logrank_p"] = float(lr.p_value)
fig, ax = plt.subplots(figsize=(5.2, 4.2))
curves = []
for lab, col in (("Low", "#2b6cb0"), ("Intermediate", "#718096"), ("High", "#c53030")):
    g = c[c.tertile == lab]
    kmf = KaplanMeierFitter().fit(g.time_years, g.event, label=f"{lab} (n={len(g)})")
    kmf.plot_survival_function(ax=ax, ci_show=False, color=col)
    sf = kmf.survival_function_.iloc[:, 0]
    curves.append(pd.DataFrame({"tertile": lab, "n": len(g), "events": int(g.event.sum()), "time_years": sf.index, "survival": sf.values}))
pd.concat(curves).to_csv(FIG / "km_tertile_curves.csv", index=False, float_format="%.6g")   # aggregate curve, no patient rows
ax.set_xlabel("Years from sample"); ax.set_ylabel("Treatment-free probability"); ax.set_xlim(0, 15)
ax.set_title("CLL-map held-out expression score (ICGC + DFCI)", fontsize=10)
ax.text(0.98, 0.95, f"log-rank p = {lr.p_value:.1e}", transform=ax.transAxes, ha="right", va="top", fontsize=9)
fig.tight_layout(); save(fig, FIG / "km_cllmap_heldout.png", dpi=200)

# within-IGHV KM
fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
for ax, lab in zip(axs, ("mutated", "unmutated")):
    g0 = c[c.IGHV_mut == lab]
    for t, col in (("Low", "#2b6cb0"), ("Intermediate", "#718096"), ("High", "#c53030")):
        g = g0[g0.tertile == t]
        KaplanMeierFitter().fit(g.time_years, g.event, label=f"{t} (n={len(g)})").plot_survival_function(ax=ax, ci_show=False, color=col)
    p = multivariate_logrank_test(g0.time_years, g0.tertile, g0.event).p_value
    out[f"km_logrank_p_{lab}"] = float(p)
    ax.set_title(f"{'M' if lab == 'mutated' else 'U'}-CLL  (log-rank p = {p:.1e})", fontsize=10); ax.set_xlim(0, 15); ax.set_xlabel("Years from sample")
axs[0].set_ylabel("Treatment-free probability"); fig.tight_layout(); save(fig, FIG / "km_within_ighv.png", dpi=200)

print(json.dumps(out, indent=1, default=float))
write_json("13_robustness" + A.sfx, "robustness.json", out)
