"""Step 28 — Manuscript Figure 2: Kaplan-Meier curves by tertile of the held-out score in each cohort (Dec 13, 2026).

Redraws the KM panel of step 17 with the same data and the same tertile rule, fixing a layout defect: step 17 added
the numbers-at-risk table before changing the x-axis range, so the counts were printed at the old tick positions
and no longer lined up with the time axis. Here the axis (0-12 years, ticks every 2 years) is fixed first and the
at-risk counts are computed at exactly those ticks. P values are written in journal notation. Nothing else changes:
held-out risks are step 11's nested leave-one-cohort-out scores (composition-filtered gene set), tertile cut points
come from the score alone within each cohort, log-rank test across the three tertiles.

Output: docs/figures/fig2_km_heldout_by_cohort.png (and results/28_figure2_km/figure2_km.json with the log-rank P
values and numbers at risk, checked against step 17).
"""
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from lifelines.plotting import add_at_risk_counts
from cllttft.paths import RESULTS, REPO, DATA, write_json
from cllttft.cllmap import cohort

warnings.filterwarnings("ignore")
VARIANT = "_composition_free"
COHORTS = ["GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI"]
NAME = {"GSE39671": "GSE39671", "GSE22762": "GSE22762", "CLLMAP_ICGC": "CLL-map ICGC", "CLLMAP_DFCI": "CLL-map DFCI"}
COLORS = (("Low", "#2b6cb0"), ("Intermediate", "#718096"), ("High", "#c53030"))
XMAX, TICKS = 12, np.arange(0, 13, 2)
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def p_text(p):
    if p >= 0.001:
        return f"P = {p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return f"P = {m} × 10" + str(int(e)).translate(SUP)


def survival():
    clin = cohort()
    s = {k: pd.read_csv(DATA / f"{k.lower()}_survival_aligned.csv", index_col=0) for k in ("GSE39671", "GSE22762")}
    s["CLLMAP_ICGC"] = clin[clin.cohort == "ICGC"][["time_years", "event"]]
    s["CLLMAP_DFCI"] = clin[clin.cohort == "DFCI"][["time_years", "event"]]
    return s


def draw(sizes=(9, 8, 7)):
    base, mid, small = sizes
    surv = survival()
    fig, axs = plt.subplots(2, 2, figsize=(6.9, 7.6), sharey=True)
    out = {}
    for ax, h in zip(axs.ravel(), COHORTS):
        risk = pd.read_csv(RESULTS / ("11_multicohort_loco" + VARIANT) / f"heldout_risk_{h}.csv", index_col=0).risk
        y = surv[h].loc[risk.index]
        T, E, s = y.time_years.values, y.event.values.astype(int), risk.values
        tert = pd.qcut(s, 3, labels=["Low", "Intermediate", "High"])
        p = float(multivariate_logrank_test(T, tert, E).p_value)
        ax.set_xlim(0, XMAX); ax.set_xticks(TICKS); ax.set_ylim(0, 1.03)
        kmfs = []
        for lab, col in COLORS:
            m = np.asarray(tert == lab)
            kmf = KaplanMeierFitter().fit(T[m], E[m], label=f"{lab} tertile")
            kmf.plot_survival_function(ax=ax, ci_show=False, color=col, legend=False, lw=1.6)
            kmfs.append(kmf)
        ax.set_xlim(0, XMAX); ax.set_xticks(TICKS)
        add_at_risk_counts(*kmfs, ax=ax, rows_to_show=["At risk"], xticks=list(TICKS), fontsize=small)
        n_fu = int((T > 0).sum())
        fu = f"n = {len(T)}" + (f" ({n_fu} with follow-up)" if n_fu < len(T) else "")
        ax.set_title(f"{NAME[h]}, {fu}\nLog-rank {p_text(p)}", fontsize=base, loc="left")
        ax.set_xlabel("Years from sample", fontsize=base)
        ax.tick_params(labelsize=small)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        at_risk = {lab: [int((T[np.asarray(tert == lab)] >= t).sum()) for t in TICKS] for lab, _ in COLORS}
        out[h] = {"n": int(len(T)), "events": int(E.sum()), "logrank_p": p, "ticks_years": TICKS.tolist(), "at_risk": at_risk}
    for ax in axs[:, 0]:
        ax.set_ylabel("Treatment-free probability", fontsize=base)
    hl, ll = axs[0, 0].get_legend_handles_labels()
    fig.legend(hl, ll, loc="upper center", ncol=3, frameon=False, fontsize=mid)
    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=2.0)
    return fig, out


if __name__ == "__main__":
    fig, out = draw()
    dest = REPO / "docs" / "figures" / "fig2_km_heldout_by_cohort.png"
    fig.savefig(dest, dpi=400, bbox_inches="tight", metadata={"Software": None})
    ref = json.loads((RESULTS / ("17_heldout_calibration_tdauc" + VARIANT) / "heldout_calibration_tdauc.json").read_text())
    for h in COHORTS:
        out[h]["matches_step17_p"] = bool(np.isclose(out[h]["logrank_p"], ref[h]["km_logrank_p"], rtol=1e-9))
        assert out[h]["matches_step17_p"], h
    write_json("28_figure2_km", "figure2_km.json", out)
    print({h: (out[h]["n"], f"{out[h]['logrank_p']:.2e}", out[h]["at_risk"]["Low"][:3]) for h in COHORTS})
