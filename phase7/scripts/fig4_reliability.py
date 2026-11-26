"""Figure 4 | Study B: censoring-aware accuracy, calibration and robustness (DFCI held-out)."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

import data
from plotkit import interval_row
from style import C, MM, ROOT, set_style, panel_label, export, export_panel

set_style()
R = data.study_b_results()
E6 = R["e06"]
M = data.MODELS
off = {"clinical": -0.22, "molecular": 0.0, "combined": 0.22}
short = {"clinical": "Clinical only", "molecular": "Molecular only", "combined": "Combined"}

fig = plt.figure(figsize=(183 * MM, 128 * MM))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1, 1.15], wspace=0.42, hspace=0.52,
              left=0.08, right=0.975, top=0.91, bottom=0.085)

# ---------------- a: IPCW AUC at 1 and 3 years
ax_a = fig.add_subplot(gs[0, 0])
for m in M:
    xs = np.array([0, 1]) + off[m]
    ys = [R["auc1"][M.index(m)], R["auc3"][M.index(m)]]
    ax_a.plot(xs, ys, "o", ms=4.2, color=C[m], label=short[m], zorder=3)
    for x, y in zip(xs, ys):
        ax_a.text(x, y + 0.012, f"{y:.3f}", ha="center", va="bottom", fontsize=5.2)
ax_a.axhline(0.5, color=C["ref"], lw=0.6, ls=(0, (3, 2)))
ax_a.text(1.45, 0.505, "Chance", color=C["ref"], fontsize=5.5, ha="right", va="bottom")
ax_a.set_xticks([0, 1])
ax_a.set_xticklabels([f"1 year\n{E6['combined']['1']['cases']} events / {E6['combined']['1']['controls']} controls",
                      f"3 years\n{E6['combined']['3']['cases']} events / {E6['combined']['3']['controls']} controls"])
ax_a.set_xlim(-0.5, 1.5); ax_a.set_ylim(0.45, 0.9)
ax_a.set_ylabel("Time-dependent AUC (IPCW)")
ax_a.set_title("Censoring-adjusted discrimination", loc="left", fontsize=7)
ax_a.legend(loc="upper left", fontsize=5.5, ncol=3, handletextpad=0.2, columnspacing=0.8, borderaxespad=0.1)
ax_a.text(0.99, 0.02, "Point estimates; uncertainty not archived", transform=ax_a.transAxes,
          ha="right", va="bottom", fontsize=5.2, color="#4D4D4D")

# ---------------- b: Brier scores (1 y, 3 y) and integrated Brier score
ax_b = fig.add_subplot(gs[0, 1])
pos = {"1": 0, "3": 1, "ibs": 2.35}
for m in M:
    i = M.index(m)
    for key, val in (("1", R["brier1"][i]), ("3", R["brier3"][i]), ("ibs", R["ibs"][i])):
        x = pos[key] + off[m]
        ax_b.bar(x, val, width=0.2, color=C[m], edgecolor="none", label=short[m] if key == "1" else None)
        ax_b.text(x, val + 0.004, f"{val:.3f}", ha="center", va="bottom", fontsize=5.0, rotation=90)
ax_b.axvline(1.68, color=C["ref"], lw=0.5)
ax_b.set_xticks([0, 1, 2.35])
ax_b.set_xticklabels(["1 year", "3 years", "Integrated\n(days 33–1,096)"])
ax_b.set_ylim(0, 0.27); ax_b.set_xlim(-0.45, 2.75)
ax_b.set_ylabel("Brier score (lower is better)")
ax_b.set_title("Overall prediction error", loc="left", fontsize=7)
ax_b.legend(loc="upper left", fontsize=5.5, ncol=3, handletextpad=0.3, columnspacing=0.8, borderaxespad=0.1)

# ---------------- c: 3-year calibration, combined model
ax_c = fig.add_subplot(gs[1, 0])
grp = E6["combined"]["3"]["calibration_groups"]
unc = R["cal_unc"]["combined"]["3"]["groups"]
names = ["Lower", "Middle", "Upper"]
ax_c.plot([0, 1], [0, 1], color="black", lw=0.6, ls=(0, (3, 2)), zorder=1)
ax_c.text(0.70, 0.73, "Ideal", rotation=45, fontsize=5.5, ha="center", va="center",
          rotation_mode="anchor", transform_rotates_text=True)
for k, (g, u) in enumerate(zip(grp, unc)):
    x, y = g["predicted"], g["observed"]
    if u["ci"] is not None:
        ax_c.plot([x, x], u["ci"], color=C["combined"], lw=1.0)
    ax_c.plot(x, y, "o", ms=4.5, color=C["combined"], zorder=3)
    left = k == 0
    ax_c.text(x + (-0.025 if left else 0.025), y + (0.03 if left else 0), f"{names[k]} tertile\nn = {g['n']}",
              fontsize=5.2, va="center", ha="right" if left else "left")
ov = R["cal_unc"]["combined"]["3"]["overall"]
pm = E6["combined"]["3"]["predicted"]
ax_c.plot([pm, pm], ov["ci"], color="black", lw=1.0)
ax_c.plot(pm, ov["observed"], "D", ms=4.2, mfc="white", mec="black", mew=1.0, zorder=3)
ax_c.annotate("", xy=(pm - 0.012, ov["observed"] + 0.012), xytext=(0.345, 0.47),
              arrowprops=dict(arrowstyle="-", lw=0.4, color="black"))
ax_c.text(0.35, 0.47, f"All patients (n = 98)\nmean predicted {pm*100:.1f}%\nobserved {ov['observed']*100:.1f}%",
          fontsize=5.2, va="bottom", ha="right")
ax_c.set_xlim(0, 0.8); ax_c.set_ylim(0, 0.8)
ax_c.set_xticks([0, .2, .4, .6, .8]); ax_c.set_yticks([0, .2, .4, .6, .8])
ax_c.set_xticklabels(["0", "20", "40", "60", "80"]); ax_c.set_yticklabels(["0", "20", "40", "60", "80"])
ax_c.set_aspect("equal")
ax_c.set_xlabel("Mean predicted 3-year FFS event risk (%)")
ax_c.set_ylabel("Observed 3-year event risk (%)\nKaplan–Meier, 95% CI")
ax_c.set_title("3-year calibration, combined model", loc="left", fontsize=7)
ax_c.text(0.02, 0.78, "Below the line = risk overestimated", fontsize=5.5, va="top", ha="left")

# ---------------- d: sensitivity analyses
ax_d = fig.add_subplot(gs[1, 1])
S, SP = R["sens"], R["sens_paired"]
rows = [("primary", "Primary combined model", "29 genes, zero-day records excluded"),
        ("zero_day", "Zero-day records included", "3 records set to 1 day"),
        ("no_y", "Y-linked genes removed", "EIF1AY, KDM5D (27 genes)"),
        ("sex_adj", "Sex added as covariate", "age + IGHV + sex + 29 genes")]
ann = {"primary": "", "zero_day": "Identical estimate",
       "no_y": "Δ vs primary {:+.4f}\n(95% CI {:+.3f} to {:+.3f})".format(SP["combined27-combined"][0], *SP["combined27-combined"][1]),
       "sex_adj": "Δ vs sex-adjusted clinical {:+.3f}\n(95% CI {:+.3f} to {:+.3f})".format(SP["combined_sex-clinical_sex"][0], *SP["combined_sex-clinical_sex"][1])}
for i, (k, lab, sub) in enumerate(rows):
    y = 3 - i
    if k == "primary":
        lo, hi = R["primary_ci"]
        interval_row(ax_d, y, S[k], lo, hi, C["combined"], ms=4.2, lw=1.1)
    else:
        ax_d.plot(S[k], y, "o", ms=4.2, mfc="white", mec=C["combined"], mew=1.0, zorder=3)
    ax_d.text(0.815, y, f"{S[k]:.3f}", ha="left", va="center", fontsize=5.5)
    if ann[k]:
        ax_d.text(0.555, y - 0.12, __import__("re").sub(r"-(?=\d)", "−", ann[k]), ha="left", va="top", fontsize=5.0, color="#4D4D4D",
                  linespacing=1.15)
ax_d.axvline(S["primary"], color=C["combined"], lw=0.5, ls=(0, (2, 2)), zorder=0)
ax_d.set_yticks([3, 2, 1, 0])
ax_d.set_yticklabels([f"{r[1]}\n{r[2]}" for r in rows], fontsize=5.5)
ax_d.set_ylim(-0.75, 4.0); ax_d.set_xlim(0.55, 0.85)
ax_d.set_xticks([0.6, 0.7, 0.8])
ax_d.set_xlabel("Held-out C-index (DFCI, n = 98)")
ax_d.spines["left"].set_visible(False); ax_d.tick_params(axis="y", length=0)
ax_d.set_title("Sensitivity analyses", loc="left", fontsize=7)
ax_d.legend(handles=[Line2D([], [], marker="o", ls="-", color=C["combined"], ms=3.5, lw=0.9, label="95% bootstrap CI archived"),
                     Line2D([], [], marker="o", ls="none", mfc="white", mec=C["combined"], ms=3.5, label="Point estimate only")],
            loc="upper right", bbox_to_anchor=(1.0, 1.02), fontsize=5.2, borderaxespad=0.0, handlelength=1.4, ncol=2,
            columnspacing=1.0)

fig.text(0.01, 0.985, "Study B · held-out DFCI cohort (n = 98; 44 FFS events) · models fitted on ICGC only; "
         "Breslow baseline hazard from ICGC; no recalibration", fontsize=6, ha="left", va="top")
for ax, l, dx in ((ax_a, "a", -0.075), (ax_b, "b", -0.075), (ax_c, "c", -0.075), (ax_d, "d", 0)):
    x = {"a": ax_a.get_position().x0 - 0.075, "b": ax_b.get_position().x0 - 0.075, "c": 0.005, "d": 0.41}[l]
    panel_label(fig, (x, ax.get_position().y1 + 0.03), l)

export(fig, "Figure4_reliability_robustness", ROOT / "figures/publication")
pan = ROOT / "figures/individual_panels"
for ax, n in ((ax_a, "Fig4a_IPCW_AUC"), (ax_b, "Fig4b_Brier"), (ax_c, "Fig4c_calibration_3y"), (ax_d, "Fig4d_sensitivity")):
    export_panel(fig, [ax], n, pan)

rows_out = []
for m in M:
    i = M.index(m)
    rows_out.append({"model": m, "auc_1y": R["auc1"][i], "auc_3y": R["auc3"][i], "brier_1y": R["brier1"][i],
                     "brier_3y": R["brier3"][i], "integrated_brier": R["ibs"][i]})
pd.DataFrame(rows_out).to_csv(ROOT / "source_data/aggregate/Fig4ab_auc_brier.csv", index=False)
pd.DataFrame([{"tertile": names[k], "n": g["n"], "mean_predicted_3y": g["predicted"], "observed_km_3y": g["observed"],
               "ci_low": (u["ci"] or [None, None])[0], "ci_high": (u["ci"] or [None, None])[1]}
              for k, (g, u) in enumerate(zip(grp, unc))]).to_csv(ROOT / "source_data/aggregate/Fig4c_calibration_combined_3y.csv", index=False)
pd.DataFrame([{"analysis": k, "cindex": S[k]} for k in S]).to_csv(ROOT / "source_data/aggregate/Fig4d_sensitivity.csv", index=False)
print("Figure 4 done")
