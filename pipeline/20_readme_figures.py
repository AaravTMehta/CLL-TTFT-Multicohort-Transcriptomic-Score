"""Step 20 — Summary figures for README.md / docs, drawn only from committed results (no patient data needed).

Fig 1  held-out Harrell's C (95% CI) per cohort: Model 4 locked specification (step 19 E), Model 4 and Model 3
       procedures (nested, step 11) and locked Model 1
Fig 2  CLL-map TTFT discrimination (10 x 5-fold CV mean +/- SD): clinical/genomic markers vs expression
"""
import json
from cllttft.plotting import plt, save
from cllttft.paths import RESULTS, REPO

OUT = REPO / "docs" / "figures"; OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
load = lambda p: json.loads((RESULTS / p).read_text())

# ---------- Fig 1
m4 = load("11_multicohort_loco_composition_free/multicohort_loco.json")["nested_loco"]
m3 = load("11_multicohort_loco/multicohort_loco.json")["nested_loco"]
wp2 = load("05_cllmap_external_validation/cllmap_external_validation.json")["model1"]["by_cohort"]
# Model 1 in GSE22762: C and 5,000-bootstrap CI from the September 2026 revision (legacy core metrics)
core = json.loads((REPO / "legacy" / "june2026_pipeline" / "FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json").read_text())
ext = next(v for v in core.values() if isinstance(v, dict) and "cindex_95ci_lower" in v)
m1 = {"GSE22762": (ext["cindex"], [ext["cindex_95ci_lower"], ext["cindex_95ci_upper"]]),
      "CLLMAP_ICGC": (wp2["ICGC"]["C"], wp2["ICGC"]["ci"]), "CLLMAP_DFCI": (wp2["DFCI"]["C"], wp2["DFCI"]["ci"])}
rows = [("GSE22762", "GSE22762  microarray, PBMC  (n 70)"), ("CLLMAP_ICGC", "CLL-map ICGC  RNA-seq  (n 240)"),
        ("CLLMAP_DFCI", "CLL-map DFCI  RNA-seq  (n 95)"), ("GSE39671", "GSE39671  microarray  (n 130)")]
AQUA = "#00b894"
lk = load("19_model4_checks/model4_checks.json")["E_locked_specification"]["per_cohort"]
NAVY = "#123a6b"
series = [(lk, NAVY, 0.3, "Model 4, locked specification refit without the cohort"),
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
fig.tight_layout(); save(fig, OUT / "fig1_heldout_discrimination.png", dpi=220)

# ---------- Fig 2
b = load("10_clinical_genomic_benchmark/clinical_genomic_benchmark.json")["models"]
x = load("12_integrated_cllmap_composition_free/integrated_cllmap.json")["summary"]
items = [("IGHV only", b["B0_IGHV"]["fold_mean"], b["B0_IGHV"]["fold_sd"]),
         ("IGHV + FISH panel (TP53, ATM, tri12, del13q)", b["B2_IGHV_FISHpanel"]["fold_mean"], b["B2_IGHV_FISHpanel"]["fold_sd"]),
         ("IGHV + full genomics + age + sex", b["B3_full_genomic"]["fold_mean"], b["B3_full_genomic"]["fold_sd"]),
         ("CLL-map expression clusters (published)", b["P1_expression_cluster_published"]["fold_mean"], b["P1_expression_cluster_published"]["fold_sd"]),
         ("Expression score (200 genes, fit in CV)", x["X"]["mean"], x["X"]["sd"]),
         ("Expression + IGHV + genomics (stacked)", x["GX"]["mean"], x["GX"]["sd"])]
fig, ax = plt.subplots(figsize=(7.0, 2.8))
for i, (lab, m, s) in enumerate(items):
    y = len(items) - 1 - i
    ax.plot([m - s, m + s], [y, y], color=BLUE, lw=2, solid_capstyle="round"); ax.plot(m, y, "o", ms=8, color=BLUE, mec="white", mew=2)
    ax.text(m + s + 0.006, y, f"{m:.3f}", va="center", color=INK, fontsize=8)
ax.set_yticks(range(len(items))); ax.set_yticklabels([i[0] for i in items][::-1])
ax.set_xlim(0.6, 0.85); ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
ax.set_xlabel("Harrell's C in CLL-map (n 335), 10 × 5-fold CV, mean ± SD")
fig.tight_layout(); save(fig, OUT / "fig2_cllmap_benchmark.png", dpi=220)
print("written:", sorted(p.name for p in OUT.glob("fig*.png")))
