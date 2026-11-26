"""Figure 5 | Conceptual: clinical problem, proposed translation workflow and disease adaptation.
Editable vector objects only; panel a trajectories are illustrative, not patient data."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D

from style import C, MM, ROOT, set_style, panel_label, export, export_panel

set_style()
LW = 0.6
DASH = (0, (3, 2))


def box(ax, x, y, w, h, head, body="", ls="-", ec="black", fc="white", fs=6, lw=LW):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, ls=ls))
    if body:
        ax.text(x + w / 2, y + h - 1.4, head, ha="center", va="top", fontsize=fs, fontweight="bold")
        ax.text(x + w / 2, y + h - 5.2, body, ha="center", va="top", fontsize=fs - 0.7, linespacing=1.25)
    else:
        ax.text(x + w / 2, y + h / 2, head, ha="center", va="center", fontsize=fs, linespacing=1.25)


def arrow(ax, p0, p1, ls="-", color="black", lw=LW):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=5, lw=lw, color=color, linestyle=ls,
                                 shrinkA=0, shrinkB=0))


fig = plt.figure(figsize=(183 * MM, 92 * MM))
gs = GridSpec(1, 3, figure=fig, width_ratios=[0.78, 0.92, 1.38], wspace=0.13, left=0.045, right=0.995,
              top=0.90, bottom=0.04)

# ------------------------------------------------------------ a: conceptual trajectories
ax = fig.add_subplot(gs[0])
t = np.linspace(0, 10, 300)
curves = [(0.12 + 0.012 * t, "-", "Stable for many years"),
          (0.12 + 0.0035 * t ** 2.2, (0, (5, 1.5)), "Slow progression"),
          (0.12 + 0.11 * t ** 1.25, (0, (1.5, 1.2)), "Early progression")]
for y, ls, lab in curves:
    ax.plot(t, y, color="black", lw=1.0, ls=ls, label=lab)
ax.axhline(0.62, color=C["high"], lw=0.7, ls=DASH)
ax.text(10, 0.645, "Treatment indicated\n(clinical criteria)", ha="right", va="bottom", fontsize=5.5, color="black")
ax.plot(0, 0.12, "o", ms=4, color="black", zorder=3)
ax.annotate("Same diagnosis,\nsimilar presentation", xy=(0.15, 0.13), xytext=(1.2, 0.33), fontsize=5.5,
            arrowprops=dict(arrowstyle="-", lw=0.4))
ax.set_xlim(0, 10); ax.set_ylim(0, 1.1)
ax.set_xticks([]); ax.set_yticks([])
ax.set_xlabel("Time since diagnosis")
ax.set_ylabel("Disease burden")
ax.legend(loc="upper right", fontsize=5.5, handlelength=2.2, borderaxespad=0.2)
ax.set_title("Variable disease trajectories", loc="left", fontsize=7)
ax.text(0.98, 0.02, "Conceptual illustration;\nnot patient data", transform=ax.transAxes, ha="right", va="bottom",
        fontsize=5.5, style="italic")

# ------------------------------------------------------------ b: proposed translation workflow
axb = fig.add_subplot(gs[1]); axb.set_xlim(0, 60); axb.set_ylim(0, 92); axb.axis("off")
axb.set_title("Proposed translation workflow", loc="left", fontsize=7)
steps = [("Standardised molecular\nmeasurement", "-", "Retrospective public data"),
         ("Clinical assessment\n(age, IGHV status)", "-", "Retrospective public data"),
         ("Integrated risk estimate", "-", "Evaluated retrospectively;\ncalibration not adequate"),
         ("Clinician interpretation", DASH, "Not evaluated"),
         ("Counselling and\nsurveillance research", DASH, "Future study; no\ntreatment recommendation")]
h, gap, y0 = 12.5, 4.6, 86
for i, (lab, ls, note) in enumerate(steps):
    y = y0 - (i + 1) * h - i * gap
    ec = "black" if ls == "-" else C["future"]
    box(axb, 1, y, 32, h, lab, ls=ls, ec=ec, fc=C["light"] if ls == "-" else "white", fs=5.8)
    axb.text(35, y + h / 2, note, fontsize=5.3, va="center", ha="left", linespacing=1.2,
             color="black" if ls == "-" else "#4D4D4D")
    if i:
        arrow(axb, (17, y + h + gap - 0.1), (17, y + h + 0.1), ls="-" if ls == "-" else DASH,
              color="black" if ls == "-" else C["future"])

# ------------------------------------------------------------ c: disease adaptation
axc = fig.add_subplot(gs[2]); axc.set_xlim(0, 76); axc.set_ylim(0, 92); axc.axis("off")
axc.set_title("Adapting the method, not the gene signature", loc="left", fontsize=7)
axc.add_patch(Rectangle((1, 56), 74, 30, fc=C["light"], ec="black", lw=LW))
axc.text(3, 84.2, "Reusable methodology", fontsize=6, fontweight="bold", va="top")
for k, line in enumerate(["Define a disease-specific, clinically meaningful endpoint",
                          "Discover features using development data only",
                          "Fit a penalised Cox model with nested tuning",
                          "Lock the model; evaluate once in an independent cohort",
                          "Report discrimination, calibration and incremental value"]):
    axc.text(3, 78.6 - k * 4.4, f"{k + 1}", fontsize=5.5, va="top", fontweight="bold")
    axc.text(6.5, 78.6 - k * 4.4, line, fontsize=5.5, va="top")
REQ = "Would need new\ndisease-specific\ndata, discovery\nand validation"
cols = [("CLL", "Evidence\nobtained\n(retrospective)", "-",
         "A: external\nC-index 0.720\nB: ΔC-index\n+0.027 (95% CI\nincludes 0);\nrisk over-\nestimated"),
        ("Follicular\nlymphoma", "Not\nvalidated", DASH, REQ),
        ("Localised\nprostate\ncancer", "Not\nvalidated", DASH, REQ),
        ("Other\nvariable-\nprogression\ndiseases", "Not\nvalidated", DASH, REQ)]
w, g = 17.0, 2.0
for i, (name, status, ls, body) in enumerate(cols):
    x = 1 + i * (w + g)
    ec = "black" if ls == "-" else C["future"]
    axc.add_patch(Rectangle((x, 7), w, 41, fc="white", ec=ec, lw=0.9 if ls == "-" else LW, ls=ls))
    axc.text(x + w / 2, 46.5, name, ha="center", va="top", fontsize=5.8, fontweight="bold", linespacing=1.15)
    axc.text(x + w / 2, 34.0, status, ha="center", va="top", fontsize=5.3, style="italic", linespacing=1.15)
    axc.text(x + w / 2, 24.5, body, ha="center", va="top", fontsize=5.0, linespacing=1.25,
             color="black" if ls == "-" else "#4D4D4D")
    arrow(axc, (x + w / 2, 56), (x + w / 2, 48.2), ls=ls, color=ec)
axc.text(38, 51.8, "Fitted CLL genes and coefficients are disease-specific and are not transferred",
         ha="center", va="center", fontsize=5.0, style="italic", bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
axc.legend(handles=[Line2D([], [], color="black", lw=0.8, label="Evidence in this project"),
                    Line2D([], [], color=C["future"], lw=0.8, ls=DASH, label="Proposed / unvalidated")],
           loc="lower center", bbox_to_anchor=(0.5, -0.04), fontsize=5.2, ncol=2, handlelength=2.0, columnspacing=1.5)

panel_label(fig, (0.005, 0.925), "a")
panel_label(fig, (axb.get_position().x0 - 0.018, 0.925), "b")
panel_label(fig, (axc.get_position().x0 - 0.018, 0.925), "c")
export(fig, "Figure5_clinical_impact_framework", ROOT / "figures/publication")
pan = ROOT / "figures/individual_panels"
export_panel(fig, [ax], "Fig5a_trajectories_conceptual", pan)
export_panel(fig, [axb], "Fig5b_translation_workflow", pan)
export_panel(fig, [axc], "Fig5c_disease_adaptation", pan)
print("Figure 5 done")
