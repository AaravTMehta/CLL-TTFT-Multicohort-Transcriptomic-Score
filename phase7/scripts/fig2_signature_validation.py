"""Figure 2 | Study A: 30-gene microarray signature and locked external validation."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, TwoSlopeNorm
from matplotlib.gridspec import GridSpec

import data
from plotkit import km_panel, interval_row
from style import C, MM, ROOT, set_style, panel_label, export, export_panel, fmt_p

set_style()
ext, st = data.study_a_external()
coef = data.study_a_coefficients().sort_values("coefficient")  # bottom->top: negative..positive
nest = data.study_a_nested()

fig = plt.figure(figsize=(183 * MM, 178 * MM))
gs = GridSpec(2, 1, figure=fig, height_ratios=[1.0, 0.92], hspace=0.30,
              left=0.10, right=0.985, top=0.965, bottom=0.07)
top = gs[0].subgridspec(3, 3, width_ratios=[1.0, 0.13, 0.33], height_ratios=[0.045, 0.045, 1],
                        wspace=0.02, hspace=0.06)
bot = gs[1].subgridspec(2, 2, width_ratios=[1.55, 1], height_ratios=[1, 0.20],
                        wspace=0.42, hspace=0.42)

# ---------------- a: heatmap (external cohort, n = 70; columns ordered by locked risk score)
order = ext.sort_values("risk_score").index
genes = list(coef.gene)[::-1]  # top row = most positive coefficient
# Display normalisation: model inputs are log2 RMA expression standardised with the frozen
# GSE39671 scaler (used for scoring). For display only, each gene row is re-standardised
# within GSE22762 so cross-cohort platform/batch offsets do not dominate the colour scale.
Zd = ext.loc[order, ["z_" + g for g in genes]]
M = ((Zd - Zd.mean()) / Zd.std(ddof=1)).T.values
clip = 2.5
ax_g = fig.add_subplot(top[0, 0]); ax_e = fig.add_subplot(top[1, 0]); ax_h = fig.add_subplot(top[2, 0])
grp = (ext.loc[order, "group"] == "high").astype(int).values[None, :]
evt = ext.loc[order, "event"].values[None, :]
ax_g.imshow(grp, aspect="auto", cmap=ListedColormap([C["low"], C["high"]]), vmin=0, vmax=1,
            interpolation="nearest")
ax_e.imshow(evt, aspect="auto", cmap=ListedColormap([C["censored"], C["event"]]), vmin=0, vmax=1,
            interpolation="nearest")
im = ax_h.imshow(np.clip(M, -clip, clip), aspect="auto", cmap="RdBu_r",
                 norm=TwoSlopeNorm(0, -clip, clip), interpolation="nearest")
n_low = int((ext.group == "low").sum())
for a in (ax_g, ax_e, ax_h):
    a.set_xticks([])
    for s in a.spines.values():
        s.set_visible(True); s.set_linewidth(0.4)
    a.axvline(n_low - 0.5, color="black", lw=0.6)
ax_g.set_yticks([0]); ax_g.set_yticklabels(["Risk group"], fontsize=6); ax_g.tick_params(axis="y", length=0, pad=1.5)
ax_e.set_yticks([0]); ax_e.set_yticklabels(["Treated"], fontsize=6); ax_e.tick_params(axis="y", length=0, pad=1.5)
ax_h.set_xlabel(f"GSE22762 samples (n = {st['n']}), ordered by locked risk score (low → high)", labelpad=3)
ax_g.text((n_low - 1) / 2, -0.95, f"Low risk (n = {st['low']})", ha="center", va="bottom", fontsize=6, color=C["low"])
ax_g.text(n_low + (st['high'] - 1) / 2, -0.95, f"High risk (n = {st['high']})", ha="center", va="bottom",
          fontsize=6, color=C["high"])
# gene labels on the left of the heatmap (shared row order with panel b)
ax_h.set_yticks(range(len(genes)))
ax_h.set_yticklabels(genes, fontsize=5.2, style="italic")
ax_h.tick_params(axis="y", length=0, pad=1.5)
# colour bar + event key (compact, beneath right of heatmap)
cax = fig.add_axes([0.0, 0.0, 0.1, 0.01])
bb = ax_h.get_position()
cax.set_position([bb.x1 - 0.20, bb.y0 - 0.052, 0.20, 0.009])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-2, -1, 0, 1, 2])
cb.outline.set_linewidth(0.4); cb.ax.tick_params(labelsize=5.5, length=1.5, width=0.4, pad=1)
cax.set_title("Row z-score within GSE22762", fontsize=5.5, pad=2)
for i, (lab, col) in enumerate([("Event", C["event"]), ("Censored", C["censored"])]):
    x0 = bb.x0 + i * 0.075
    fig.patches.append(plt.Rectangle((x0, bb.y0 - 0.050), 0.009, 0.009, transform=fig.transFigure,
                                     facecolor=col, edgecolor="black", lw=0.3))
    fig.text(x0 + 0.012, bb.y0 - 0.0455, lab, fontsize=5.5, va="center")

# ---------------- b: signed Ridge Cox coefficients (frozen September model)
ax_b = fig.add_subplot(top[2, 2])
y = np.arange(len(genes))
vals = coef.set_index("gene").loc[genes, "coefficient"].values
cols = [C["high"] if v > 0 else C["low"] for v in vals]
ax_b.hlines(y, 0, vals, color=cols, lw=1.6, capstyle="butt")
ax_b.plot(vals, y, "o", ms=2.2, color="black", mew=0)
ax_b.axvline(0, color="black", lw=0.5)
ax_b.set_ylim(len(genes) - 0.5, -0.5)
ax_b.set_yticks([])
ax_b.spines["left"].set_visible(False)
ax_b.set_xlim(-0.115, 0.105)
ax_b.set_xticks([-0.05, 0, 0.05, 0.1])
ax_b.set_xticklabels(["−0.05", "0", "0.05", "0.10"])
ax_b.set_xlabel("Ridge Cox coefficient\n(per development-cohort SD)")
npos = int((vals > 0).sum())
ax_b.text(-0.112, 1.0, f"Positive ({npos} genes):\nhigher expression,\nhigher model risk", ha="left", va="top",
          fontsize=5.3, color=C["high"], linespacing=1.25)
ax_b.text(0.103, len(genes) - 1.0, f"Negative\n({len(genes) - npos} genes):\nhigher\nexpression,\nlower model\nrisk",
          ha="right", va="bottom", fontsize=5.3, color=C["low"], linespacing=1.25)
# connector rows: thin guides from heatmap edge to coefficient axis are implicit via shared order

# ---------------- c: Kaplan-Meier, external cohort (dominant panel)
ax_c = fig.add_subplot(bot[0, 0]); ax_t = fig.add_subplot(bot[1, 0])
d_hi, d_lo = ext[ext.group == "high"], ext[ext.group == "low"]
km_panel(ax_c, ax_t, [
    dict(label=f"Low risk (n = {st['low']}; {st['events_low']} events)", short="Low",
         time=d_lo.time_years, event=d_lo.event, color=C["low"]),
    dict(label=f"High risk (n = {st['high']}; {st['events_high']} events)", short="High",
         time=d_hi.time_years, event=d_hi.event, color=C["high"])],
    xmax=5.6, xticks=[0, 1, 2, 3, 4, 5], ylabel="Probability treatment-free",
    xlabel="Years (source-defined time to treatment)")
ax_c.legend(loc="upper right", fontsize=6, handlelength=1.6, borderaxespad=0.2)
ax_c.text(0.03, 0.05,
          f"HR {st['hr']:.2f} (95% CI {st['hr_ci'][0]:.2f}–{st['hr_ci'][1]:.2f})\n"
          f"Log-rank {fmt_p(st['logrank_p'])}\n"
          f"C-index {st['cindex']:.3f} (95% CI {st['cindex_ci'][0]:.3f}–{st['cindex_ci'][1]:.3f})\n"
          "Threshold: locked development-cohort median",
          transform=ax_c.transAxes, fontsize=6, va="bottom", ha="left", linespacing=1.35)
ax_c.set_title("Locked external validation, GSE22762 (n = 70; 35 events)", loc="left", fontsize=7)

# ---------------- d: fully nested discovery vs external
ax_d = fig.add_subplot(bot[:, 1])
f = np.array(nest["folds"])
jit = np.array([-0.10, 0.06, -0.04, 0.10, -0.07])
ax_d.plot(np.zeros(5) + jit, f, "o", ms=3.4, mfc="white", mec="black", mew=0.7, zorder=3)
ax_d.errorbar(0.32, nest["mean"], yerr=nest["sd"], fmt="s", ms=3.6, color="black", capsize=2,
              elinewidth=0.8, capthick=0.8, zorder=3)
lo, hi = st["cindex_ci"]
ax_d.plot([1.15, 1.15], [lo, hi], color="black", lw=0.9)
ax_d.plot([1.10, 1.20], [lo, lo], color="black", lw=0.9); ax_d.plot([1.10, 1.20], [hi, hi], color="black", lw=0.9)
ax_d.plot(1.15, st["cindex"], "D", ms=4, color="black", zorder=3)
ax_d.axhline(0.5, color=C["ref"], lw=0.6, ls=(0, (3, 2)))
ax_d.text(1.62, 0.503, "Chance (0.5)", fontsize=5.5, color=C["ref"], ha="right", va="bottom")
ax_d.axvline(0.74, color=C["ref"], lw=0.4)
ax_d.set_xlim(-0.35, 1.65); ax_d.set_ylim(0.45, 0.85)
ax_d.set_xticks([0.1, 1.15])
ax_d.set_xticklabels(["Fully nested\ndiscovery (GSE39671)\n5 outer folds", "Locked external\n(GSE22762)\nn = 70"])
ax_d.set_ylabel("Harrell's C-index")
ax_d.text(0.32 + 0.09, nest["mean"], f"{nest['mean']:.3f}\n± {nest['sd']:.3f} SD", fontsize=5.5,
          va="center", ha="left")
ax_d.text(1.25, st["cindex"], f"{st['cindex']:.3f}", fontsize=5.5, va="center", ha="left")
from matplotlib.lines import Line2D
ax_d.legend(handles=[Line2D([], [], ls="none", marker="o", ms=3.4, mfc="white", mec="black", mew=0.7, label="Outer-fold C-index"),
                     Line2D([], [], ls="-", marker="s", ms=3.4, color="black", lw=0.8, label="Mean ± SD across folds"),
                     Line2D([], [], ls="-", marker="D", ms=3.4, color="black", lw=0.8, label="Estimate (95% bootstrap CI)")],
            loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=5.3, handlelength=1.2, borderaxespad=0.1, labelspacing=0.5)
ax_d.set_title("Internal and external discrimination", loc="left", fontsize=7)

# panel labels
panel_label(fig, (0.005, 0.968), "a")
panel_label(fig, (ax_b.get_position().x0 - 0.075, 0.968), "b")
panel_label(fig, (0.005, ax_c.get_position().y1 + 0.012), "c")
panel_label(fig, (ax_d.get_position().x0 - 0.075, ax_c.get_position().y1 + 0.012), "d")

out = ROOT / "figures" / "publication"
export(fig, "Figure2_signature_external_validation", out)
pan = ROOT / "figures" / "individual_panels"
export_panel(fig, [ax_g, ax_e, ax_h, cax], "Fig2a_heatmap", pan)
export_panel(fig, [ax_b], "Fig2b_coefficients", pan)
export_panel(fig, [ax_c, ax_t], "Fig2c_KM_external", pan)
export_panel(fig, [ax_d], "Fig2d_nested_vs_external", pan)

# aggregate (repository-safe) source data
pd.DataFrame({"gene": genes, "coefficient": vals}).to_csv(ROOT / "source_data/aggregate/Fig2b_coefficients.csv", index=False)
pd.DataFrame({"fold": range(1, 6), "outer_cindex": f, "selected_penalty": nest["penalties"],
              "overlap_with_original_30": nest["overlap"]}).to_csv(ROOT / "source_data/aggregate/Fig2d_nested_folds.csv", index=False)
# private patient-level source data (not for GitHub)
ext.loc[order].drop(columns=[c for c in ext.columns if c.startswith("z_")]).reset_index(drop=True)\
   .rename_axis("display_order").to_csv(ROOT / "source_data/private/Fig2c_external_patient_level.csv")
ext.loc[order, ["z_" + g for g in genes] + ["group", "event"]].reset_index(drop=True)\
   .to_csv(ROOT / "source_data/private/Fig2a_heatmap_matrix.csv")
print("Figure 2 done")
