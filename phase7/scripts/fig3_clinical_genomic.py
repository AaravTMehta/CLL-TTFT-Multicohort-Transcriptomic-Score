"""Figure 3 | Study B: clinical-genomic integration for failure-free survival (FFS)."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

import data
from plotkit import km_panel, interval_row
from style import C, MM, ROOT, MODEL_LABEL, set_style, panel_label, export, export_panel, fmt_p

set_style()
R = data.study_b_results()
coh = data.study_b_cohorts()
pred = data.dfci_predictions()

fig = plt.figure(figsize=(183 * MM, 96 * MM))
gs = GridSpec(2, 3, figure=fig, width_ratios=[1, 0.95, 1.55], height_ratios=[1, 0.20],
              wspace=0.75, hspace=0.42, left=0.155, right=0.985, top=0.875, bottom=0.085)

# ---------------- a: C-index with 95% CIs
ax_a = fig.add_subplot(gs[:, 0])
rows = ["combined", "molecular", "clinical"]
for i, m in enumerate(rows):
    lo, hi = R["ci"][m]
    interval_row(ax_a, i, R["c"][m], lo, hi, C[m], ms=4.2, lw=1.1)
    ax_a.text(R["c"][m], i + 0.22, f"{R['c'][m]:.3f} ({lo:.3f}–{hi:.3f})", va="bottom", ha="center", fontsize=5.3)
ax_a.axvline(0.5, color=C["ref"], lw=0.6, ls=(0, (3, 2)))
ax_a.text(0.505, -0.45, "Chance", color=C["ref"], fontsize=5.5, va="center", ha="left")
ax_a.set_yticks(range(3))
ax_a.set_yticklabels(["Combined\nage + IGHV + 29 genes", "Molecular only\n29 genes", "Clinical only\nage + IGHV"],
                     fontsize=6)
for t, m in zip(ax_a.get_yticklabels(), rows):
    t.set_color("black")
ax_a.set_ylim(-0.6, 3.2)
ax_a.set_xlim(0.45, 0.85)
ax_a.set_xticks([0.5, 0.6, 0.7, 0.8])
ax_a.set_xlabel("Harrell's C-index (95% bootstrap CI)")
ax_a.spines["left"].set_visible(False); ax_a.tick_params(axis="y", length=0)
ax_a.set_title("Held-out discrimination", loc="left", fontsize=7)

# ---------------- b: paired bootstrap differences
ax_b = fig.add_subplot(gs[:, 1])
comps = [("combined-clinical", "Combined − clinical\n(primary)"),
         ("molecular-clinical", "Molecular − clinical"),
         ("combined-molecular", "Combined − molecular")]
for i, (k, lab) in enumerate(comps):
    d, (lo, hi) = R["diff"][k]
    col = "black" if i == 0 else "#5A5A5A"
    interval_row(ax_b, 2 - i, d, lo, hi, col, ms=4.2 if i == 0 else 3.4, lw=1.2 if i == 0 else 0.8,
                 filled=(i == 0))
    ax_b.text(d, 2 - i + 0.22, f"{d:+.3f} ({lo:+.3f} to {hi:+.3f})".replace("-", "−"), ha="center", va="bottom", fontsize=5.3,
              bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none"), zorder=4)
ax_b.axvline(0, color="black", lw=0.9)
ax_b.set_yticks([2, 1, 0]); ax_b.set_yticklabels([c[1] for c in comps], fontsize=6)
ax_b.set_ylim(-0.6, 3.2)
ax_b.set_xlim(-0.08, 0.12)
ax_b.set_xticks([-0.05, 0, 0.05, 0.1]); ax_b.set_xticklabels(["−0.05", "0", "0.05", "0.10"])
ax_b.set_xlabel("Δ C-index (paired bootstrap 95% CI)")
ax_b.spines["left"].set_visible(False); ax_b.tick_params(axis="y", length=0)
ax_b.set_title("Incremental discrimination", loc="left", fontsize=7)
ax_b.text(0.02, 3.12, f"All 95% CIs include 0\n({R['n_boot']:,} paired resamples)", ha="left", va="top",
          fontsize=5.5, linespacing=1.2)

# ---------------- c: KM, combined model, DFCI
ax_c = fig.add_subplot(gs[0, 2]); ax_t = fig.add_subplot(gs[1, 2])
ks = R["km_stats"]
if pred is not None:
    hi = pred.combined.values >= ks["threshold"]
    assert hi.sum() == ks["high"]
    yrs = pred.time.values / 365.25
    ev = pred.event.values
    km_panel(ax_c, ax_t, [
        dict(label=f"Low (n = {(~hi).sum()}; {ev[~hi].sum()} events)", short="Low", time=yrs[~hi], event=ev[~hi], color=C["low"]),
        dict(label=f"High (n = {hi.sum()}; {ev[hi].sum()} events)", short="High", time=yrs[hi], event=ev[hi], color=C["high"])],
        xmax=float(np.ceil(yrs.max())), xticks=list(range(0, int(np.ceil(yrs.max())) + 1, 2)),
        ylabel="Probability failure-free", xlabel="Years from reference sample (FFS)")
    ax_c.legend(loc="upper right", fontsize=5.5)
    ax_c.text(0.03, 0.04, f"HR {ks['hr']:.2f} (95% CI {ks['hr_ci'][0]:.2f}–{ks['hr_ci'][1]:.2f})\n"
              f"Log-rank {fmt_p(ks['logrank_p'])}\nThreshold: ICGC training median (locked)",
              transform=ax_c.transAxes, fontsize=5.5, va="bottom")
    pd.DataFrame({"time_years": yrs, "event": ev, "combined_score": pred.combined.values,
                  "group": np.where(hi, "high", "low")}).sort_values("combined_score").reset_index(drop=True)\
      .to_csv(ROOT / "source_data/private/Fig3c_DFCI_patient_level.csv", index_label="display_order")
    status = "rendered from archived patient-level predictions"
else:
    for a in (ax_c,):
        a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values():
            s.set_visible(True); s.set_linestyle((0, (3, 2))); s.set_linewidth(0.6); s.set_color(C["ref"])
    ax_t.axis("off")
    ax_c.text(0.5, 0.80, "Kaplan–Meier panel pending", ha="center", va="center", fontsize=6.5,
              fontweight="bold", transform=ax_c.transAxes)
    ax_c.text(0.5, 0.52,
              "Needs archived patient-level file\nE05_heldout_predictions.csv (or the\nCLL-map TPM matrix to regenerate it).\n"
              "Not reconstructed from aggregates.", ha="center", va="center", fontsize=5.5, transform=ax_c.transAxes,
              linespacing=1.3)
    ax_c.text(0.5, 0.17, f"Archived summary (verification.json):\nhigh {ks['high']} / low {98 - ks['high']}\n"
              f"HR {ks['hr']:.2f} (95% CI {ks['hr_ci'][0]:.2f}–{ks['hr_ci'][1]:.2f})\nlog-rank {fmt_p(ks['logrank_p'])}",
              ha="center", va="center", fontsize=5.5, transform=ax_c.transAxes)
    status = "PENDING: patient-level predictions unavailable"
ax_c.set_title("Combined-model risk groups, DFCI", loc="left", fontsize=7)

fig.text(0.01, 0.975, "Study B · RNA-seq · endpoint: failure-free survival (FFS; composite, not time to treatment) · "
         f"development ICGC n = {coh['ICGC']['n']} ({coh['ICGC']['events']} events); "
         f"held-out DFCI n = {coh['DFCI']['n']} ({coh['DFCI']['events']} events)",
         fontsize=6, ha="left", va="top", color="black")

panel_label(fig, (0.005, 0.895), "a")
panel_label(fig, (ax_b.get_position().x0 - 0.115, 0.895), "b")
panel_label(fig, (ax_c.get_position().x0 - 0.075, 0.895), "c")

export(fig, "Figure3_clinical_genomic_integration", ROOT / "figures/publication")
pan = ROOT / "figures/individual_panels"
export_panel(fig, [ax_a], "Fig3a_cindex_models", pan)
export_panel(fig, [ax_b], "Fig3b_paired_differences", pan)
export_panel(fig, [ax_c, ax_t], "Fig3c_KM_combined_DFCI", pan)

pd.DataFrame([{"model": m, "cindex": R["c"][m], "ci_low": R["ci"][m][0], "ci_high": R["ci"][m][1]} for m in data.MODELS])\
  .to_csv(ROOT / "source_data/aggregate/Fig3a_cindex.csv", index=False)
pd.DataFrame([{"comparison": k, "delta": d, "ci_low": c[0], "ci_high": c[1]} for k, (d, c) in R["diff"].items()])\
  .to_csv(ROOT / "source_data/aggregate/Fig3b_paired_differences.csv", index=False)
print("Figure 3 done;", "panel c", status)
