"""Step 30 — Manuscript Figures 1 and 3 at print resolution (Dec 13, 2026). Same data and rules as before.

Figure 1  held-out Harrell's C per cohort (as step 20 Fig 1), saved at 400 dpi instead of 300 dpi (the manuscript
          copy was 221 dpi at print size). Drawn from committed results only.
Figure 3  Kaplan-Meier by tertile of the held-out score in IGHV-mutated CLL-map patients (as step 13). Fixes:
          (1) the x-axis (0-15 years, ticks every 3 years) is set before the numbers-at-risk table, so the counts
          line up with the ticks (step 13 changed the axis afterwards); (2) the y-axis starts at 0; (3) log-rank P in
          journal notation. Tertile cut points: within each CLL-map cohort over all patients (step 13 rule).
          Needs the CLL-map participant, treatment and iCoMut files (CLL_DATA).
Outputs: docs/figures/fig1_heldout_discrimination.png, docs/figures/fig3_km_mcll.png, results/30_manuscript_figures/figures.json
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
from cllttft.paths import RESULTS, REPO, write_json

warnings.filterwarnings("ignore")
OUT = REPO / "docs" / "figures"
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
load = lambda p: json.loads((RESULTS / p).read_text())


def p_text(p):
    if p >= 0.001:
        return f"P = {p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return f"P = {m} × 10" + str(int(e)).translate(SUP)


def figure1():
    BLUE, ORANGE, INK, INK2, GRID, AQUA, NAVY = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6", "#00b894", "#123a6b"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
    m4 = load("11_multicohort_loco_composition_free/multicohort_loco.json")["nested_loco"]
    m3 = load("11_multicohort_loco/multicohort_loco.json")["nested_loco"]
    wp2 = load("05_cllmap_external_validation/cllmap_external_validation.json")["model1"]["by_cohort"]
    core = json.loads((REPO / "legacy" / "june2026_pipeline" / "FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json").read_text())
    ext = next(v for v in core.values() if isinstance(v, dict) and "cindex_95ci_lower" in v)
    m1 = {"GSE22762": (ext["cindex"], [ext["cindex_95ci_lower"], ext["cindex_95ci_upper"]]),
          "CLLMAP_ICGC": (wp2["ICGC"]["C"], wp2["ICGC"]["ci"]), "CLLMAP_DFCI": (wp2["DFCI"]["C"], wp2["DFCI"]["ci"])}
    rows = [("GSE22762", "GSE22762  microarray, PBMC  (n 70)"), ("CLLMAP_ICGC", "CLL-map ICGC  RNA-seq  (n 240)"),
            ("CLLMAP_DFCI", "CLL-map DFCI  RNA-seq  (n 95)"), ("GSE39671", "GSE39671  microarray  (n 130)")]
    lk = load("19_model4_checks/model4_checks.json")["E_locked_specification"]["per_cohort"]
    series = [(lk, NAVY, 0.3, "Model 4, locked specification (configuration chosen using all cohorts; optimistic)"),
              (m4, BLUE, 0.1, "Model 4 procedure, nested (configuration chosen without the cohort)"),
              (m3, AQUA, -0.1, "Model 3 procedure (all genes), nested"),
              (m1, ORANGE, -0.3, "Model 1, locked 30-gene signature")]
    fig, ax = plt.subplots(figsize=(7.2, 4.9))
    for i, (k, lab) in enumerate(rows):
        y = len(rows) - 1 - i
        for src, col, off, _ in series:
            if k not in src:
                if src is m1:
                    ax.text(0.505, y + off, "Model 1 development cohort (not external)", va="center", color=INK2, fontsize=7)
                continue
            c, ci = (src[k]["C"], src[k]["ci"]) if isinstance(src[k], dict) else src[k]
            ax.plot(ci, [y + off] * 2, color=col, lw=2, solid_capstyle="round")
            ax.plot(c, y + off, "o", ms=7, color=col, mec="white", mew=1.5)
            ax.text(ci[1] + 0.008, y + off, f"{c:.3f}", va="center", color=INK, fontsize=7.5)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[1] for r in rows][::-1])
    ax.axvline(0.5, color=INK2, lw=0.8, ls=(0, (2, 2))); ax.set_xlim(0.5, 0.92); ax.set_ylim(-0.55, len(rows) - 0.45)
    ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Harrell's C in the held-out cohort (95% CI)")
    for _, col, _, lab in series:
        ax.plot([], [], "o", color=col, label=lab)
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, frameon=False, fontsize=7.5)
    fig.tight_layout()
    return fig


def figure3():
    from cllttft.cllmap import cohort
    plt.rcParams.update(plt.rcParamsDefault); plt.rcParams.update({"font.family": "DejaVu Sans"})
    c = cohort()
    r = pd.concat([pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_CLLMAP_{k}.csv", index_col=0).risk
                   for k in ("ICGC", "DFCI")])
    c["score_z"] = r.reindex(c.index)
    c["score_z"] = c.groupby("cohort").score_z.transform(lambda s: (s - s.mean()) / s.std())
    c["tertile"] = c.groupby("cohort").score_z.transform(lambda s: pd.qcut(s, 3, labels=False)).map({0: "Low", 1: "Intermediate", 2: "High"})
    g0 = c[c.IGHV_mut == "mutated"]
    p = float(multivariate_logrank_test(g0.time_years, g0.tertile, g0.event).p_value)
    ticks = np.arange(0, 16, 3)
    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    ax.set_xlim(0, 15); ax.set_xticks(ticks); ax.set_ylim(0, 1.03)
    kmfs = []
    for t, col in (("Low", "#2b6cb0"), ("Intermediate", "#718096"), ("High", "#c53030")):
        g = g0[g0.tertile == t]
        kmf = KaplanMeierFitter().fit(g.time_years, g.event, label=f"{t} tertile")
        kmf.plot_survival_function(ax=ax, ci_show=False, color=col, lw=1.6)
        kmfs.append(kmf)
    ax.set_xlim(0, 15); ax.set_xticks(ticks); ax.set_ylim(0, 1.03)
    add_at_risk_counts(*kmfs, ax=ax, rows_to_show=["At risk"], xticks=list(ticks), fontsize=7)
    ax.set_title(f"IGHV-mutated CLL, n = {len(g0)} ({int((g0.time_years > 0).sum())} with follow-up)\nLog-rank {p_text(p)}", fontsize=9, loc="left")
    ax.set_xlabel("Years from sample", fontsize=9); ax.set_ylabel("Treatment-free probability", fontsize=9)
    ax.tick_params(labelsize=8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.tight_layout()
    at_risk = {t: [int(((g0[g0.tertile == t].time_years >= x) & (g0[g0.tertile == t].time_years > 0)).sum()) for x in ticks] for t in ("Low", "Intermediate", "High")}
    return fig, {"n": int(len(g0)), "events": int(g0.event.sum()), "logrank_p": p, "ticks_years": ticks.tolist(), "at_risk": at_risk}


if __name__ == "__main__":
    f1 = figure1(); f1.savefig(OUT / "fig1_heldout_discrimination.png", dpi=400, metadata={"Software": None}); plt.close(f1)
    f3, info = figure3(); f3.savefig(OUT / "fig3_km_mcll.png", dpi=400, bbox_inches="tight", metadata={"Software": None}); plt.close(f3)
    ref = load("13_robustness_composition_free/robustness.json")["km_logrank_p_mutated"]
    info["matches_step13_p"] = bool(np.isclose(info["logrank_p"], ref, rtol=1e-9)); assert info["matches_step13_p"]
    write_json("30_manuscript_figures", "figures.json", {"figure3": info})
    print(info)
