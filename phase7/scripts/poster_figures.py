"""HOSA poster figures (48 x 36 in landscape), drawn at actual print size.

Two sets:
  figures/poster/         simplified poster set (P3, P4 are two-plot composites)
  figures/poster_strict/  conservative fallback: five single-element images
All text >= 24 pt at print size (captions are set on the poster itself, >= 18 pt).
Values come from the same verified sources as the publication figures."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D

import data
from plotkit import km_panel, interval_row
from style import C, ROOT, set_style, export, fmt_p

S = 4.4                     # scale factor relative to publication style
set_style(S)
F = dict(body=28, small=24, title=32, big=36)   # point sizes at print size
plt.rcParams.update({"xtick.labelsize": F["small"] + 2, "ytick.labelsize": F["small"] + 2,
                     "axes.labelsize": F["body"], "legend.fontsize": F["small"] + 2,
                     "axes.titlesize": F["title"]})
OUT, STRICT = ROOT / "figures/poster", ROOT / "figures/poster_strict"
DASH = (0, (3, 2))
ext, A = data.study_a_external()
R = data.study_b_results()
coh = data.study_b_cohorts()
nest = data.study_a_nested()


def save(fig, name, both=True, strict_name=None):
    export(fig, name, OUT, dpi=300)
    if both:
        export(fig, strict_name or name, STRICT, dpi=300)
    plt.close(fig)


def arrow(ax, p0, p1, ls="-", color="black", lw=2.2):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=22, lw=lw, color=color, linestyle=ls,
                                 shrinkA=0, shrinkB=0))


# ---------------------------------------------------------------- P1 study design (single element)
fig = plt.figure(figsize=(20.8, 8.2))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 208); ax.set_ylim(0, 82); ax.axis("off")
stages = ["Public\nretrospective\ndata", "Disease-specific\nendpoint", "Feature\ndiscovery",
          "Ridge Cox\nmodel", "Locked\nindependent\ntest"]
lanes = [("Study A", "Microarray · time to treatment",
          ["GSE39671\nn = 130", "Time to first\ntreatment", "30 genes\nselected", "Frozen\nSept. model", "GSE22762\nn = 70"]),
         ("Study B", "RNA-seq · failure-free survival",
          ["CLL-map + age,\nIGHV status", "Failure-free\nsurvival", "29 mapped genes\n(fixed)", "Refitted on\nICGC n = 253", "DFCI held-out\nn = 98"])]
x0, w, gap = 40, 33, 3.5
for i, s in enumerate(stages):
    x = x0 + i * (w + gap)
    ax.add_patch(Rectangle((x, 62), w, 17, fc=C["light"], ec="black", lw=2.2))
    ax.text(x + w / 2, 70.5, s, ha="center", va="center", fontsize=F["small"] + 2, fontweight="bold", linespacing=1.1)
    if i:
        arrow(ax, (x - gap + 0.2, 70.5), (x - 0.3, 70.5))
for j, (lab, sub, cells) in enumerate(lanes):
    y = 33 - j * 30
    ax.text(1, y + 15, lab, fontsize=F["title"], fontweight="bold", va="center")
    ax.text(1, y + 7, sub.replace(" · ", "\n"), fontsize=F["small"], va="center", linespacing=1.15)
    for i, t in enumerate(cells):
        x = x0 + i * (w + gap)
        ax.add_patch(Rectangle((x, y + 1), w, 24, fc="white", ec="black", lw=1.8))
        ax.text(x + w / 2, y + 13, t, ha="center", va="center", fontsize=F["body"], linespacing=1.15)
        if i:
            arrow(ax, (x - gap + 0.2, y + 13), (x - 0.3, y + 13), lw=1.6)
save(fig, "P1_study_design")

# ---------------------------------------------------------------- P2 Study A Kaplan-Meier (single element)
fig = plt.figure(figsize=(15, 11))
axk = fig.add_axes([0.17, 0.33, 0.79, 0.60]); axt = fig.add_axes([0.17, 0.03, 0.79, 0.14])
hi, lo = ext[ext.group == "high"], ext[ext.group == "low"]
km_panel(axk, axt, [
    dict(label=f"Low risk (n = {A['low']})", short="Low", time=lo.time_years, event=lo.event, color=C["low"]),
    dict(label=f"High risk (n = {A['high']})", short="High", time=hi.time_years, event=hi.event, color=C["high"])],
    xmax=5.6, xticks=[0, 1, 2, 3, 4, 5], ylabel="Probability treatment-free", xlabel="Years",
    scale=2.6, censor_ms=5, table_fs=F["small"] + 2, label_fs=F["small"] + 2)
axk.legend(loc="upper right", fontsize=F["body"])
axk.text(0.03, 0.04, f"HR {A['hr']:.2f} (95% CI {A['hr_ci'][0]:.2f}–{A['hr_ci'][1]:.2f})\nLog-rank {fmt_p(A['logrank_p'])}\n"
         f"C-index {A['cindex']:.2f} (95% CI {A['cindex_ci'][0]:.2f}–{A['cindex_ci'][1]:.2f})",
         transform=axk.transAxes, fontsize=F["body"], va="bottom", linespacing=1.3)
axk.set_title("Study A: locked external validation (GSE22762, n = 70)", loc="left", fontsize=F["title"])
save(fig, "P2_StudyA_external_KM")

# ---------------------------------------------------------------- P3 Study B comparison
labels = {"clinical": "Clinical only\n(age + IGHV)", "molecular": "Molecular only\n(29 genes)",
          "combined": "Combined"}
order = ["combined", "molecular", "clinical"]


def cindex_axes(ax, note_delta=False):
    for i, m in enumerate(order):
        lo_, hi_ = R["ci"][m]
        interval_row(ax, i, R["c"][m], lo_, hi_, C[m], ms=20, lw=4.5)
        ax.text(R["c"][m], i + 0.27, f"{R['c'][m]:.3f}", ha="center", va="bottom", fontsize=F["body"])
    ax.axvline(0.5, color=C["ref"], lw=2, ls=DASH)
    ax.text(0.505, -0.55, "Chance", color="#6E6E6E", fontsize=F["small"], va="center")
    ax.set_yticks(range(3)); ax.set_yticklabels([labels[m] for m in order], fontsize=F["body"])
    ax.set_ylim(-0.8, 2.8); ax.set_xlim(0.45, 0.85); ax.set_xticks([0.5, 0.6, 0.7, 0.8])
    ax.set_xlabel("C-index (95% CI), held-out DFCI n = 98")
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    if note_delta:
        d, (a, b) = R["diff"]["combined-clinical"]
        ax.text(0.45, 3.05, f"Added value of genes (combined − clinical):\n{d:+.3f} (95% CI {a:+.3f} to {b:+.3f}); inconclusive"
                .replace("-0", "−0"), fontsize=F["small"], va="top", ha="left", zorder=5,
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))


# composite (poster set)
fig = plt.figure(figsize=(18, 8.5))
a1 = fig.add_axes([0.21, 0.17, 0.40, 0.70]); a2 = fig.add_axes([0.70, 0.17, 0.28, 0.70])
cindex_axes(a1)
a1.set_title("Discrimination", loc="left")
d, (a, b) = R["diff"]["combined-clinical"]
interval_row(a2, 0, d, a, b, "black", ms=20, lw=4.5)
a2.axvline(0, color="black", lw=3)
a2.text(d, 0.18, f"{d:+.3f}".replace("-", "−"), ha="center", va="bottom", fontsize=F["body"])
a2.text(0.02, -0.55, f"95% CI {a:+.3f} to {b:+.3f}".replace("-0", "−0"), fontsize=F["small"], va="center", ha="center",
        bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
a2.set_ylim(-0.8, 1.0); a2.set_yticks([]); a2.spines["left"].set_visible(False)
a2.set_xlim(-0.08, 0.12); a2.set_xticks([-0.05, 0, 0.05, 0.1]); a2.set_xticklabels(["−0.05", "0", "0.05", "0.10"])
a2.set_xlabel("Δ C-index, combined − clinical")
a2.set_title("Added value: inconclusive", loc="left")
save(fig, "P3_StudyB_model_comparison", both=False)
# strict single element
fig = plt.figure(figsize=(15, 8.5))
a1 = fig.add_axes([0.25, 0.17, 0.72, 0.68])
cindex_axes(a1, note_delta=True)
a1.set_ylim(-0.8, 3.15)
a1.set_title("Study B: failure-free survival, held-out cohort", loc="left")
export(fig, "P3_StudyB_model_comparison_single", STRICT, dpi=300); plt.close(fig)

# ---------------------------------------------------------------- P4 calibration (+ Brier in composite)
E6 = R["e06"]
grp = E6["combined"]["3"]["calibration_groups"]; unc = R["cal_unc"]["combined"]["3"]["groups"]
ov = R["cal_unc"]["combined"]["3"]["overall"]; pm = E6["combined"]["3"]["predicted"]


def calib(ax):
    ax.plot([0, 1], [0, 1], color="black", lw=2, ls=DASH)
    ax.text(0.71, 0.75, "Ideal", rotation=45, fontsize=F["small"], ha="center", va="center", rotation_mode="anchor",
            transform_rotates_text=True)
    for k, (g, u) in enumerate(zip(grp, unc)):
        if u["ci"]:
            ax.plot([g["predicted"]] * 2, u["ci"], color=C["combined"], lw=4)
        ax.plot(g["predicted"], g["observed"], "o", ms=20, color=C["combined"], zorder=3)
        ax.text(g["predicted"] + (0.03 if k else -0.03), g["observed"], f"n = {g['n']}", fontsize=F["small"],
                va="center", ha="left" if k else "right")
    ax.plot([pm] * 2, ov["ci"], color="black", lw=3.5)
    ax.plot(pm, ov["observed"], "D", ms=18, mfc="white", mec="black", mew=3.5, zorder=3)
    ax.text(0.02, 0.78, f"All patients:\npredicted {pm*100:.0f}%\nobserved {ov['observed']*100:.0f}%\n→ risk overestimated",
            fontsize=F["body"], va="top", linespacing=1.2)
    ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8); ax.set_aspect("equal")
    t = [0, .2, .4, .6, .8]; ax.set_xticks(t); ax.set_yticks(t)
    ax.set_xticklabels(["0", "20", "40", "60", "80"]); ax.set_yticklabels(["0", "20", "40", "60", "80"])
    ax.set_xlabel("Predicted 3-year risk (%)"); ax.set_ylabel("Observed 3-year risk (%)")


fig = plt.figure(figsize=(11, 10.5))
ax = fig.add_axes([0.17, 0.13, 0.78, 0.76]); calib(ax)
ax.set_title("3-year calibration (combined model)", loc="left")
export(fig, "P4_calibration_3y", STRICT, dpi=300); plt.close(fig)
fig = plt.figure(figsize=(19, 9.5))
ax = fig.add_axes([0.08, 0.14, 0.40, 0.75]); calib(ax); ax.set_title("3-year calibration (combined)", loc="left")
ab = fig.add_axes([0.60, 0.14, 0.38, 0.75])
for m, xo in zip(data.MODELS, (-0.25, 0, 0.25)):
    i = data.MODELS.index(m)
    for x, v in ((0, R["auc3"][i]), (1, R["brier3"][i])):
        ab.bar(x + xo, v, width=0.24, color=C[m], label=["Clinical", "Molecular", "Combined"][i] if x == 0 else None)
        ab.text(x + xo, v + 0.01, f"{v:.2f}", ha="center", va="bottom", fontsize=F["small"])
ab.set_xticks([0, 1]); ab.set_xticklabels(["3-year AUC\n(higher better)", "3-year Brier\n(lower better)"])
ab.set_ylim(0, 1.0); ab.set_yticks([0, .25, .5, .75, 1.0])
ab.legend(loc="upper right", fontsize=F["small"], ncol=1)
ab.set_title("3-year accuracy", loc="left")
save(fig, "P4_reliability", both=False)

# ---------------------------------------------------------------- P5 framework (single element)
fig = plt.figure(figsize=(20, 8))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 200); ax.set_ylim(0, 80); ax.axis("off")
ax.add_patch(Rectangle((2, 50), 196, 27, fc=C["light"], ec="black", lw=2.2))
ax.text(100, 70.5, "Reusable method", ha="center", va="center", fontsize=F["title"], fontweight="bold")
ax.text(100, 58, "Disease-specific endpoint  →  development-only discovery  →  penalised Cox  →  locked independent test",
        ha="center", va="center", fontsize=F["body"])
items = [("CLL", "Tested in this project\n(retrospective)", "-"), ("Follicular lymphoma", "Not yet tested", DASH),
         ("Localised prostate cancer", "Not yet tested", DASH), ("Other variable diseases", "Not yet tested", DASH)]
w, g = 46, 4.6
for i, (n, s, ls) in enumerate(items):
    x = 2 + i * (w + g)
    col = "black" if ls == "-" else "#8C8C8C"
    ax.add_patch(Rectangle((x, 6), w, 30, fc="white", ec=col, lw=3.2 if ls == "-" else 2.2, ls=ls))
    ax.text(x + w / 2, 27, n, ha="center", va="center", fontsize=F["body"], fontweight="bold")
    ax.text(x + w / 2, 15, s, ha="center", va="center", fontsize=F["small"], style="italic", linespacing=1.15,
            color="black" if ls == "-" else "#5A5A5A")
    arrow(ax, (x + w / 2, 50), (x + w / 2, 36.4), ls=ls, color=col)
ax.text(100, 1.5, "New diseases need new data, new gene discovery and new validation; CLL genes are not transferred.",
        ha="center", va="bottom", fontsize=F["small"], style="italic")
save(fig, "P5_disease_adaptable_framework")
# ---------------------------------------------------------------- P6 Study B Kaplan-Meier (optional alternative)
pred = data.dfci_predictions()
if pred is not None:
    ks = R["km_stats"]; hiB = pred.combined.values >= ks["threshold"]; assert hiB.sum() == ks["high"]
    yrs = pred.time.values / 365.25; evB = pred.event.values
    fig = plt.figure(figsize=(15, 11))
    axk = fig.add_axes([0.17, 0.33, 0.79, 0.60]); axt = fig.add_axes([0.17, 0.03, 0.79, 0.14])
    km_panel(axk, axt, [
        dict(label=f"Low risk (n = {(~hiB).sum()})", short="Low", time=yrs[~hiB], event=evB[~hiB], color=C["low"]),
        dict(label=f"High risk (n = {hiB.sum()})", short="High", time=yrs[hiB], event=evB[hiB], color=C["high"])],
        xmax=14, xticks=[0, 2, 4, 6, 8, 10, 12, 14], ylabel="Probability failure-free", xlabel="Years",
        scale=2.6, censor_ms=5, table_fs=F["small"] + 2, label_fs=F["small"] + 2)
    axk.legend(loc="upper right", fontsize=F["body"])
    axk.text(0.03, 0.04, f"HR {ks['hr']:.2f} (95% CI {ks['hr_ci'][0]:.2f}–{ks['hr_ci'][1]:.2f})\nLog-rank {fmt_p(ks['logrank_p'])}",
             transform=axk.transAxes, fontsize=F["body"], va="bottom", linespacing=1.3)
    axk.set_title("Study B: combined model, held-out DFCI (n = 98)", loc="left", fontsize=F["title"])
    export(fig, "P6_StudyB_combined_KM_optional", OUT, dpi=300); plt.close(fig)
print("Poster figures done")
