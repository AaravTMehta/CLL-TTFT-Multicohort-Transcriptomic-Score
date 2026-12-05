"""Phase 8 poster figures, drawn at exact placement size (inches) from the verified
Phase 7 data layer (phase7/scripts/data.py asserts every value against the freeze).
All text >= 24 pt at print size. No model fitting."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "phase7/scripts"))

import numpy as np  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import data  # noqa: E402
from plotkit import km_panel, interval_row  # noqa: E402
from style import C, set_style, export, fmt_p  # noqa: E402

OUT = REPO / "phase8/figures"
set_style(4.0)
FS = dict(tick=26, label=28, small=24, body=27, head=28)
plt.rcParams.update({"savefig.facecolor": "none", "xtick.labelsize": FS["tick"], "ytick.labelsize": FS["tick"],
                     "axes.labelsize": FS["label"], "legend.fontsize": FS["small"] + 1,
                     "axes.linewidth": 2.0, "xtick.major.width": 2.0, "ytick.major.width": 2.0,
                     "xtick.major.size": 9, "ytick.major.size": 9})
INK, TEAL, MUTED, RULE = "#25323A", "#48716F", "#59666D", "#C5CDCE"
DASH = (0, (4, 3))

ext, A = data.study_a_external()
R = data.study_b_results()
pred = data.dfci_predictions()
assert pred is not None, "verified DFCI predictions required (phase7 verify_recovered_predictions.py)"


def save(fig, name):
    fig.patch.set_alpha(0)
    for a in fig.axes:
        a.patch.set_alpha(0)
    export(fig, name, OUT, dpi=300)
    plt.close(fig)


def arrow(ax, p0, p1, color=INK, lw=2.2, ls="-"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=24, lw=lw, color=color,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


# ------------------------------------------------------------------ Figure 1: study design (vertical)
def fig_design(w=11.6, h=5.9, name="F1_design"):
    fig = plt.figure(figsize=(w, h)); ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w); ax.set_ylim(h, 0); ax.axis("off")
    colw, gap = (w - 0.5) / 2, 0.5
    lanes = [
        ("Study A", "30-gene microarray model\ntime to treatment", "Pre-existing model (before\nJuly 2026); nested re-test 2026",
         [("Development", "GSE39671 · n = 130\n67 events"), ("Locked external test", "GSE22762 · n = 70\nsamples · 35 events")]),
        ("Study B", "29-gene RNA-seq refit\nfailure-free survival", "New 2026–27 analysis\n",
         [("Development", "ICGC · n = 253\n155 events"), ("Held-out test", "Dana-Farber · n = 98\n44 events")]),
    ]
    for i, (name_, sub, year, steps) in enumerate(lanes):
        x = i * (colw + gap)
        ax.text(x, 0.08, name_, fontsize=32, fontweight="bold", color=INK, va="top")
        ax.text(x, 0.68, sub, fontsize=FS["small"], color=INK, va="top", linespacing=1.12)
        ax.text(x, 1.45, year, fontsize=FS["small"], color=TEAL, va="top", style="italic", linespacing=1.12)
        y, bh = 2.35, 1.42
        for k, (lab, txt) in enumerate(steps):
            last = k == len(steps) - 1
            ax.add_patch(Rectangle((x, y), colw, bh, fc="#EEF2F1" if last else "none", ec=INK if last else RULE,
                                   lw=2.6 if last else 2.0))
            ax.text(x + 0.2, y + 0.16, lab, fontsize=FS["small"], color=MUTED, va="top")
            ax.text(x + 0.2, y + 0.55, txt, fontsize=FS["small"] + 1, color=INK, va="top", linespacing=1.12,
                    fontweight="bold" if last else "normal")
            if not last:
                arrow(ax, (x + colw / 2, y + bh + 0.03), (x + colw / 2, y + bh + 0.52))
            y += bh + 0.55
    ax.plot([colw + gap / 2] * 2, [0.1, h - 0.1], color=RULE, lw=2)
    save(fig, name)


# ------------------------------------------------------------------ Figure 2: Study A KM
def fig_km_a(w=12.4, h=9.4, name="F2_studyA_KM"):
    fig = plt.figure(figsize=(w, h))
    axk = fig.add_axes([0.19, 0.335, 0.78, 0.635]); axt = fig.add_axes([0.19, 0.02, 0.78, 0.13])
    hi, lo = ext[ext.group == "high"], ext[ext.group == "low"]
    km_panel(axk, axt, [
        dict(label=f"Low risk (n = {A['low']}; {A['events_low']} events)", short="Low", time=lo.time_years,
             event=lo.event, color=C["low"]),
        dict(label=f"High risk (n = {A['high']}; {A['events_high']} events)", short="High", time=hi.time_years,
             event=hi.event, color=C["high"])],
        xmax=5.6, xticks=[0, 1, 2, 3, 4, 5], ylabel="Probability treatment-free",
        xlabel="Years (source-defined time to treatment)", scale=2.6, censor_ms=5, table_fs=FS["small"],
        label_fs=FS["small"])
    axk.legend(loc="upper right", fontsize=FS["small"], handlelength=1.4, borderaxespad=0.1)
    axk.text(0.03, 0.04, f"HR {A['hr']:.2f} (95% CI {A['hr_ci'][0]:.2f}–{A['hr_ci'][1]:.2f})\n"
             f"Log-rank P = {A['logrank_p']:.3f}\nThreshold: locked development median",
             transform=axk.transAxes, fontsize=FS["small"], va="bottom", linespacing=1.3)
    save(fig, name)


# ------------------------------------------------------------------ Figure 3: Study B C-index (+ delta)
LAB = {"clinical": "Clinical\nage + IGHV", "molecular": "Molecular\n29 genes",
       "combined": "Combined\nboth"}
ORDER = ["clinical", "molecular", "combined"]


def _cindex(ax, bracket=True):
    ys = {m: 2 - i for i, m in enumerate(ORDER)}
    for m in ORDER:
        lo, hi = R["ci"][m]
        interval_row(ax, ys[m], R["c"][m], lo, hi, C[m], ms=22, lw=4.5)
        ax.text(hi + 0.008, ys[m], f"{R['c'][m]:.3f}", va="center", ha="left", fontsize=FS["body"],
                color=INK)
    ax.axvline(0.5, color="#8A8A8A", lw=2, ls=DASH)
    ax.text(0.505, -0.62, "Chance", fontsize=FS["small"], color=MUTED, va="center")
    ax.set_yticks([ys[m] for m in ORDER]); ax.set_yticklabels([LAB[m] for m in ORDER], fontsize=FS["body"])
    ax.tick_params(axis="y", length=0, pad=10); ax.spines["left"].set_visible(False)
    ax.set_xlim(0.45, 0.9); ax.set_xticks([0.5, 0.6, 0.7, 0.8])
    ax.set_xlabel("C-index (95% bootstrap CI)")
    if bracket:
        d, (a, b) = R["diff"]["combined-clinical"]
        xb = 0.895
        ax.plot([xb, xb + 0.008, xb + 0.008, xb], [ys["clinical"], ys["clinical"], ys["combined"], ys["combined"]],
                color=INK, lw=2)
        ax.text(xb + 0.014, 1.0, f"Δ {d:+.3f}\n95% CI\n{a:+.3f} to\n{b:+.3f}".replace("-", "−"),
                fontsize=FS["small"], va="center", ha="left", color=INK, linespacing=1.15)
    ax.set_ylim(-0.85, 2.6)


def fig_cindex_single(w=12.4, h=7.4, name="F3_studyB_cindex"):
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0.20, 0.17, 0.60, 0.80])
    _cindex(ax)
    ax.set_xlim(0.45, 0.88); ax.set_xticks([0.5, 0.6, 0.7, 0.8])
    # bracket text sits right of axes area: allow via clip off
    for t in ax.texts:
        t.set_clip_on(False)
    for l in ax.lines:
        l.set_clip_on(False)
    save(fig, name)


def fig_cindex_composite(w=12.4, h=7.4, name="F3c_studyB_cindex_delta"):
    fig = plt.figure(figsize=(w, h))
    a1 = fig.add_axes([0.20, 0.20, 0.46, 0.77]); a2 = fig.add_axes([0.73, 0.20, 0.245, 0.77])
    _cindex(a1, bracket=False); a1.set_xlim(0.45, 0.88); a1.set_xticks([0.5, 0.6, 0.7, 0.8])
    for t in a1.texts:
        t.set_clip_on(False)
    d, (a, b) = R["diff"]["combined-clinical"]
    interval_row(a2, 1, d, a, b, INK, ms=22, lw=4.5)
    a2.axvline(0, color=INK, lw=3)
    a2.text(d, 1.32, f"{d:+.3f}".replace("-", "−"), ha="center", fontsize=FS["body"], color=INK)
    a2.text(0.025, 0.55, f"95% CI\n{a:+.3f} to {b:+.3f}".replace("-", "−"), ha="center", va="top",
            fontsize=FS["small"], color=INK, bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
    a2.set_ylim(-0.85, 2.6); a2.set_yticks([]); a2.spines["left"].set_visible(False)
    a2.set_xlim(-0.06, 0.1); a2.set_xticks([-0.05, 0, 0.05]); a2.set_xticklabels(["−0.05", "0", "0.05"])
    a2.set_xlabel("Δ C-index\n(comb. − clin.)")
    save(fig, name)


# ------------------------------------------------------------------ Study B KM (composite version)
def fig_km_b(w=12.4, h=8.6, name="F3k_studyB_KM"):
    ks = R["km_stats"]; hiB = pred.combined.values >= ks["threshold"]; assert hiB.sum() == ks["high"] == 52
    yrs = pred.time.values / 365.25; ev = pred.event.values
    fig = plt.figure(figsize=(w, h))
    axk = fig.add_axes([0.19, 0.345, 0.78, 0.625]); axt = fig.add_axes([0.19, 0.02, 0.78, 0.13])
    km_panel(axk, axt, [
        dict(label=f"Low risk (n = {(~hiB).sum()}; {ev[~hiB].sum()} events)", short="Low", time=yrs[~hiB],
             event=ev[~hiB], color=C["low"]),
        dict(label=f"High risk (n = {hiB.sum()}; {ev[hiB].sum()} events)", short="High", time=yrs[hiB],
             event=ev[hiB], color=C["high"])],
        xmax=14, xticks=[0, 2, 4, 6, 8, 10, 12, 14], ylabel="Probability failure-free",
        xlabel="Years from sample (failure-free survival)", scale=2.6, censor_ms=5, table_fs=FS["small"],
        label_fs=FS["small"])
    axk.legend(loc="upper right", fontsize=FS["small"], borderaxespad=0.1)
    axk.text(0.03, 0.04, f"HR {ks['hr']:.2f} (95% CI {ks['hr_ci'][0]:.2f}–{ks['hr_ci'][1]:.2f})\n"
             f"Log-rank {fmt_p(ks['logrank_p'])}", transform=axk.transAxes, fontsize=FS["small"], va="bottom",
             linespacing=1.3)
    save(fig, name)


# ------------------------------------------------------------------ Figure 4: calibration
def fig_calib(w=11.6, h=7.0, name="F4_calibration"):
    E6 = R["e06"]; grp = E6["combined"]["3"]["calibration_groups"]; unc = R["cal_unc"]["combined"]["3"]["groups"]
    ov = R["cal_unc"]["combined"]["3"]["overall"]; pm = E6["combined"]["3"]["predicted"]
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0.13, 0.17, 0.55, 0.80])
    ax.plot([0, 0.8], [0, 0.8], color=INK, lw=2.2, ls=DASH)
    ax.text(0.16, 0.205, "Perfect agreement", rotation=45, fontsize=FS["small"], ha="center", va="center",
            rotation_mode="anchor", transform_rotates_text=True, color=INK)
    names = ["Lower", "Middle", "Upper"]
    for k, (g, u) in enumerate(zip(grp, unc)):
        if u["ci"]:
            ax.plot([g["predicted"]] * 2, u["ci"], color=C["combined"], lw=4.5, solid_capstyle="butt")
        ax.plot(g["predicted"], g["observed"], "o", ms=22, color=C["combined"], zorder=3)
        ax.text(g["predicted"] + 0.03, g["observed"] + (-0.035 if k == 0 else 0),
                f"n = {g['n']}", fontsize=FS["small"], ha="left", va="center")
    ax.plot([pm] * 2, ov["ci"], color=INK, lw=4)
    ax.plot(pm, ov["observed"], "D", ms=20, mfc="white", mec=INK, mew=4, zorder=3)
    ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8); ax.set_aspect("equal")
    t = [0, .2, .4, .6, .8]; ax.set_xticks(t); ax.set_yticks(t)
    ax.set_xticklabels(["0", "20", "40", "60", "80"]); ax.set_yticklabels(["0", "20", "40", "60", "80"])
    ax.set_xlabel("Predicted 3-year risk (%)"); ax.set_ylabel("Observed 3-year risk (%)")
    # legend / key on the right
    kx = fig.add_axes([0.66, 0.17, 0.34, 0.80]); kx.axis("off"); kx.set_xlim(0, 1); kx.set_ylim(0, 1)
    kx.text(0.0, 0.98, "All patients", fontsize=FS["body"], fontweight="bold", va="top", color=INK)
    kx.text(0.0, 0.88, f"Predicted  {pm*100:.1f}%\nObserved   {ov['observed']*100:.1f}%", fontsize=FS["body"],
            va="top", color=INK, linespacing=1.35)
    kx.text(0.0, 0.66, "→ risk over-\n   estimated", fontsize=FS["body"], va="top", color=C["high"],
            linespacing=1.2)
    kx.add_line(Line2D([0.06], [0.40], marker="o", ms=20, color=C["combined"], transform=kx.transAxes))
    kx.text(0.16, 0.40, "Risk tertile", fontsize=FS["small"], va="center")
    kx.add_line(Line2D([0.06], [0.30], marker="D", ms=18, mfc="white", mec=INK, mew=4, transform=kx.transAxes))
    kx.text(0.16, 0.30, "All patients", fontsize=FS["small"], va="center")
    kx.text(0.0, 0.18, "Bars: 95% CI\n(Kaplan–Meier)", fontsize=FS["small"], va="center", color=MUTED,
            linespacing=1.2)
    save(fig, name)


def fig_calib_composite(w=11.6, h=7.0, name="F4c_calibration_accuracy"):
    """Calibration plus 3-year AUC/Brier (composite version)."""
    E6 = R["e06"]; grp = E6["combined"]["3"]["calibration_groups"]; unc = R["cal_unc"]["combined"]["3"]["groups"]
    ov = R["cal_unc"]["combined"]["3"]["overall"]; pm = E6["combined"]["3"]["predicted"]
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0.13, 0.15, 0.50, 0.80])
    ax.plot([0, 0.8], [0, 0.8], color=INK, lw=2.2, ls=DASH)
    for k, (g, u) in enumerate(zip(grp, unc)):
        if u["ci"]:
            ax.plot([g["predicted"]] * 2, u["ci"], color=C["combined"], lw=4.5)
        ax.plot(g["predicted"], g["observed"], "o", ms=20, color=C["combined"], zorder=3)
        ax.text(g["predicted"] + 0.03, g["observed"] + (-0.035 if k == 0 else 0),
                f"n = {g['n']}", fontsize=FS["small"], ha="left", va="center")
    ax.plot([pm] * 2, ov["ci"], color=INK, lw=4)
    ax.plot(pm, ov["observed"], "D", ms=18, mfc="white", mec=INK, mew=4, zorder=3)
    ax.text(0.02, 0.78, f"Predicted {pm*100:.0f}%\nObserved {ov['observed']*100:.0f}%", fontsize=FS["small"],
            va="top", linespacing=1.25)
    ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8); ax.set_aspect("equal")
    t = [0, .2, .4, .6, .8]; ax.set_xticks(t); ax.set_yticks(t)
    ax.set_xticklabels(["0", "20", "40", "60", "80"]); ax.set_yticklabels(["0", "20", "40", "60", "80"])
    ax.set_xlabel("Predicted 3-y risk (%)"); ax.set_ylabel("Observed 3-y risk (%)")
    ab = fig.add_axes([0.73, 0.15, 0.26, 0.80])
    for i, m in enumerate(data.MODELS):
        ab.barh(2 - i, R["auc3"][i], color=C[m], height=0.6)
        ab.text(R["auc3"][i] - 0.02, 2 - i, f"{R['auc3'][i]:.2f}", ha="right", va="center", color="white",
                fontsize=FS["small"], fontweight="bold")
    ab.set_yticks([2, 1, 0]); ab.set_yticklabels(["Clin.", "Mol.", "Comb."], fontsize=FS["small"])
    ab.set_xlim(0, 1); ab.set_xticks([0, 0.5, 1]); ab.set_xticklabels(["0", ".5", "1"])
    ab.set_xlabel("3-year AUC"); ab.tick_params(axis="y", length=0)
    save(fig, name)


# ------------------------------------------------------------------ Figure 5: framework
def fig_framework(w=11.6, h=5.5, name="F5_framework"):
    fig = plt.figure(figsize=(w, h)); ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w); ax.set_ylim(h, 0); ax.axis("off")
    steps = ["Define\nendpoint", "Discover genes\n(training only)", "Lock\nmodel", "Validate &\ncalibrate"]
    sw = (w - 3 * 0.45) / 4
    for i, s in enumerate(steps):
        x = i * (sw + 0.45)
        ax.add_patch(Rectangle((x, 0.05), sw, 1.55, fc="#F1F4F4", ec="none"))
        ax.text(x + sw / 2, 0.83, s, ha="center", va="center", fontsize=FS["small"], color=INK, linespacing=1.1)
        if i:
            arrow(ax, (x - 0.42, 0.83), (x - 0.04, 0.83), lw=2)
    ax.text(0, 2.05, "Reusable method", fontsize=FS["small"], color=TEAL, va="top", style="italic")
    ax.plot([0, w], [2.55, 2.55], color=RULE, lw=2)
    dis = [("CLL", "Tested here\n(retrospective)", True), ("Follicular\nlymphoma", "Not tested", False),
           ("Localized\nprostate cancer", "Not tested", False), ("Other variable-\nprogression\ndiseases",
                                                                   "Not tested", False)]
    for i, (n, s, done) in enumerate(dis):
        x = i * (sw + 0.45)
        ax.add_patch(Rectangle((x, 3.05), sw, h - 3.1, fc="white", ec=INK if done else "#9AA3A6",
                               lw=3.2 if done else 2.2, ls="-" if done else DASH))
        ax.text(x + sw / 2, 3.35, n, ha="center", va="top", fontsize=FS["small"], fontweight="bold",
                color=INK if done else MUTED, linespacing=1.1)
        ax.text(x + sw / 2, h - 0.3, s, ha="center", va="bottom", fontsize=FS["small"], style="italic",
                color=INK if done else MUTED, linespacing=1.1)
        arrow(ax, (x + sw / 2, 2.6), (x + sw / 2, 3.0), color=INK if done else "#9AA3A6", lw=2,
              ls="-" if done else DASH)
    save(fig, name)


if __name__ == "__main__":
    fig_design(); fig_km_a(); fig_cindex_single(); fig_cindex_composite(); fig_km_b()
    fig_calib(); fig_calib_composite(); fig_framework()
    print("poster figures written to", OUT)
