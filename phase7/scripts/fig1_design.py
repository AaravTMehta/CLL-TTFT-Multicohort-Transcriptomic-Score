"""Figure 1 | Study design, cohorts and fully nested evaluation architecture."""
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle, FancyArrowPatch

import data
from style import C, MM, ROOT, set_style, panel_label, export, export_panel

set_style()
coh = data.study_b_cohorts()
nest = data.study_a_nested()
core = data.json.loads((data.REPO / "FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json").read_text())["datasets"]

LW = 0.6


def box(ax, x, y, w, h, text, fc="white", ec="black", ls="-", fs=6, bold_first=False, lw=LW, ha="center"):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, ls=ls))
    if bold_first:
        head, _, rest = text.partition("\n")
        ax.text(x + w / 2 if ha == "center" else x + 1.2, y + h - 1.6, head, ha=ha, va="top", fontsize=fs,
                fontweight="bold")
        ax.text(x + w / 2 if ha == "center" else x + 1.2, y + h - 5.0, rest, ha=ha, va="top", fontsize=fs - 0.6,
                linespacing=1.25)
    else:
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, linespacing=1.25)


def arrow(ax, x0, y0, x1, y1, lw=LW, ls="-", color="black"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=5, lw=lw, color=color,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


fig = plt.figure(figsize=(183 * MM, 150 * MM))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.12], width_ratios=[1, 1.08], hspace=0.18, wspace=0.12,
              left=0.01, right=0.995, top=0.975, bottom=0.075)

# ------------------------------------------------------------ a: framework schematic
ax = fig.add_subplot(gs[0, :]); ax.set_xlim(0, 183); ax.set_ylim(0, 62); ax.axis("off")
stages = [("Public retrospective data", "Molecular profiles +\nclinical follow-up"),
          ("Endpoint definition", "Disease-specific,\nsource-defined outcome"),
          ("Feature discovery", "Development data only"),
          ("Ridge Cox modelling", "L2-penalised Cox;\npenalty tuned by CV"),
          ("Independent evaluation", "Frozen model scored once\non a separate cohort")]
x0, w, gap, ytop, h = 22, 29.5, 2.6, 46, 13
for i, (t, s) in enumerate(stages):
    x = x0 + i * (w + gap)
    box(ax, x, ytop, w, h, f"{t}\n{s}", fc=C["light"], bold_first=True)
    if i:
        arrow(ax, x - gap + 0.1, ytop + h / 2, x - 0.2, ytop + h / 2)
laneA = ["GEO GPL570 microarray\nGSE39671, GSE22762",
         "Time to first treatment\n(source-defined origin)",
         "Bootstrap feature-stability\nranking → 30 genes",
         "Penalty 1.0, l1 ratio 0\n(September model, frozen)",
         "GSE22762 (n = 70)\nlocked scaler, threshold"]
laneB = ["CLL-map RNA-seq (TPM)\n+ age, IGHV status",
         "Failure-free survival\n(published composite)",
         "Fixed 29 mapped genes\n(no new selection)",
         "Refitted on ICGC only;\n5-fold penalty tuning",
         "DFCI (n = 98), scored once;\nNHLBI (n = 10) descriptive"]
for lane, (yy, lab, sub) in enumerate([(25.5, "Study A", "microarray · TTT"), (4, "Study B", "RNA-seq · FFS")]):
    ax.text(1, yy + 7.5, lab, fontsize=6.5, fontweight="bold", va="center")
    ax.text(1, yy + 3.5, sub, fontsize=5.6, va="center")
    for i, t in enumerate(laneA if lane == 0 else laneB):
        x = x0 + i * (w + gap)
        box(ax, x, yy, w, 15, t, fs=5.6)
        if i:
            arrow(ax, x - gap + 0.1, yy + 7.5, x - 0.2, yy + 7.5, lw=0.45)
    ax.plot([0.5, 182.5], [yy + 17.2] * 2, color="#BDBDBD", lw=0.4)
ax.text(182.5, 0.3, "Studies A and B use different platforms, endpoints and fitted coefficients and are not pooled.",
        ha="right", va="bottom", fontsize=5.5, style="italic")

# ------------------------------------------------------------ b: cohort composition
axb = fig.add_subplot(gs[1, 0])
_p = axb.get_position(); axb.set_position([0.155, _p.y0, _p.x1 - 0.155 - 0.01, _p.y1 - _p.y0 - 0.03])
rows = [("GSE39671 development", core["development"]["n"], core["development"]["events"], "A", False),
        ("GSE22762 external", core["external_validation"]["n"], core["external_validation"]["events"], "A", False),
        ("ICGC development", coh["ICGC"]["n"], coh["ICGC"]["events"], "B", False),
        ("DFCI held-out", coh["DFCI"]["n"], coh["DFCI"]["events"], "B", False),
        ("NHLBI exploratory", coh["NHLBI"]["n"], coh["NHLBI"]["events"], "B", True)]
ys = [6.0, 5.0, 2.8, 1.8, 0.8]
for (lab, n, ev, st, expl), y in zip(rows, ys):
    axb.barh(y, ev, height=0.62, color=C["event"], edgecolor="black", lw=0.4, hatch="////" if expl else None,
             alpha=0.55 if expl else 1)
    axb.barh(y, n - ev, left=ev, height=0.62, color=C["censored"], edgecolor="black", lw=0.4,
             hatch="////" if expl else None)
    axb.text(n + 4, y, f"n = {n}  ({ev} events, {n - ev} censored)", va="center", fontsize=5.6)
axb.set_yticks(ys); axb.set_yticklabels([r[0] for r in rows], fontsize=6)
axb.tick_params(axis="y", length=0)
axb.spines["left"].set_visible(False)
axb.set_xlim(0, 400); axb.set_ylim(0.1, 7.7)
axb.set_xticks([0, 100, 200, 300])
axb.set_xlabel("Patients")
axb.text(0, 6.75, "Study A · microarray · time to treatment", fontsize=6, fontweight="bold", va="center")
axb.text(0, 3.55, "Study B · RNA-seq · failure-free survival", fontsize=6, fontweight="bold", va="center")
axb.axhline(4.25, color="#BDBDBD", lw=0.4)
axb.text(395, 0.55, "Hatched: descriptive only,\nnot confirmatory", fontsize=5.3, ha="right", va="center")
from matplotlib.patches import Patch
axb.legend(handles=[Patch(fc=C["event"], ec="black", lw=0.4, label="Event"),
                    Patch(fc=C["censored"], ec="black", lw=0.4, label="Censored")],
           loc="upper right", bbox_to_anchor=(1.0, 1.0), fontsize=5.6, ncol=2, handlelength=1.0, borderaxespad=0)
axb.set_title("Cohort composition", loc="left", fontsize=7, pad=8, x=-0.0)

# ------------------------------------------------------------ c: nested CV architecture
axc = fig.add_subplot(gs[1, 1]); axc.set_xlim(0, 100); axc.set_ylim(0, 76); axc.axis("off")
axc.set_title("Fully nested evaluation of the compact discovery procedure (Study A)", loc="left", fontsize=7, pad=2)
box(axc, 1, 64, 40, 9, "GSE39671 development cohort\nn = 130 (67 events)", fc=C["light"], fs=5.8)
# outer folds strip
for k in range(5):
    fc = "white" if k == 4 else "#D0D0D0"
    axc.add_patch(Rectangle((1 + k * 8, 53), 8, 6, fc=fc, ec="black", lw=0.5))
axc.text(1 + 4 * 8 + 4, 56, "test", ha="center", va="center", fontsize=5.2)
axc.text(17, 56, "outer training (4/5)", ha="center", va="center", fontsize=5.2, bbox=dict(boxstyle="square,pad=0.1", fc="#D0D0D0", ec="none"))
axc.text(43, 61.5, "5 outer folds (rotated)", ha="left", va="center", fontsize=5.5)
arrow(axc, 21, 64, 21, 59.3)
# inner loop box
axc.add_patch(Rectangle((1, 14), 64, 35, fc="white", ec="black", lw=0.6))
axc.text(2.5, 47.5, "Inside each outer training partition only", fontsize=5.8, fontweight="bold", va="top")
inner = ["3 inner folds: rank features by bootstrap stability\n(150 resamples → up to 30 genes); standardise; fit Ridge Cox",
         "Select penalty by mean inner-test C-index\n(prespecified grid 0.1, 0.5, 1, 3, 5)",
         "Re-rank features on full outer training data;\nrefit with selected penalty"]
for i, t in enumerate(inner):
    box(axc, 4, 37 - i * 10.5, 58, 8.2, t, fs=5.4)
    if i:
        arrow(axc, 33, 37 - (i - 1) * 10.5, 33, 37 - i * 10.5 + 8.4, lw=0.45)
arrow(axc, 17, 53, 17, 49.2)
box(axc, 1, 2, 64, 9, "Score the untouched outer test fold → outer-fold C-index\n"
    f"5 folds: {nest['mean']:.3f} ± {nest['sd']:.3f} (mean ± SD); {nest['bootstrap_success']:,} bootstrap fits",
    fc=C["light"], fs=5.4)
arrow(axc, 33, 16.2, 33, 11.2, lw=0.45)
axc.plot([41, 67, 67], [56, 56, 6.5], color="black", lw=0.45, ls=(0, (2, 1.5)))
arrow(axc, 67, 6.5, 65.2, 6.5, lw=0.45)
axc.text(54, 57, "test fold held aside", fontsize=5.0, ha="center", va="bottom")
# external validation, separate
axc.add_patch(Rectangle((69, 2), 30, 71, fc="white", ec=C["ref"], lw=0.6, ls=(0, (3, 2))))
axc.text(84, 71, "Separate analysis", ha="center", va="top", fontsize=5.8, fontweight="bold")
box(axc, 71, 48, 26, 17, "Frozen September\n30-gene model\n(full-cohort ranking,\npenalty 1.0)", fs=5.4)
arrow(axc, 84, 48, 84, 41.2)
box(axc, 71, 27, 26, 14, "GSE22762\nn = 70 (35 events)\nscored once", fs=5.4, fc=C["light"])
box(axc, 71, 4, 26, 19, "No refitting,\nrescaling or\nthreshold change.\nThe original fixed-panel\nCV is post-selection\n(not shown as nested).",
    fs=5.0, ec="white")

panel_label(fig, (0.005, 0.975), "a")
panel_label(fig, (0.005, axb.get_position().y1 + 0.03), "b")
panel_label(fig, (axc.get_position().x0 - 0.025, axb.get_position().y1 + 0.025), "c")

export(fig, "Figure1_study_design", ROOT / "figures/publication")
pan = ROOT / "figures/individual_panels"
export_panel(fig, [ax], "Fig1a_framework", pan)
export_panel(fig, [axb], "Fig1b_cohorts", pan)
export_panel(fig, [axc], "Fig1c_nested_cv", pan)
import pandas as pd
pd.DataFrame([{"cohort": r[0], "study": r[3], "n": r[1], "events": r[2], "censored": r[1] - r[2], "exploratory": r[4]}
              for r in rows]).to_csv(ROOT / "source_data/aggregate/Fig1b_cohorts.csv", index=False)
print("Figure 1 done")
