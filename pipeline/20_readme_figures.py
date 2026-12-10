"""Step 20 — Summary figures for README.md / docs, drawn only from committed results (no patient data needed).

Fig 1  held-out Harrell's C (95% CI) per cohort: Model 4 locked specification (step 19 E), Model 4 and Model 3
       procedures (nested, step 11) and locked Model 1
Fig 2  CLL-map TTFT discrimination (10 x 5-fold CV mean +/- SD): clinical/genomic markers vs expression
hero_loco.svg / hero_km.svg  animated README images (SVG + CSS): leave-one-cohort-out with the nested held-out C of
       each cohort; Kaplan-Meier by held-out score tertile in CLL-map (aggregate curves from step 13)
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
fig.tight_layout(); save(fig, OUT / "fig1_heldout_discrimination.png", dpi=300)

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
fig.tight_layout(); save(fig, OUT / "fig2_cllmap_benchmark.png", dpi=300)
print("written:", sorted(p.name for p in OUT.glob("fig*.png")))


# ---------- README hero animations (SVG + CSS; real numbers from results/, no patient rows)
import csv  # noqa: E402

FONT = "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif\""
BG, PANEL, TXT, SUB, MUTE = "#140c22", "#1f1533", "#ffffff", "#e3d6f5", "#a996c8"
TEAL, ORANGE2, RED, BLUE2, GREY = "#4fd1c5", "#ff9f43", "#ff6b6b", "#63b3ed", "#a0aec0"
REDUCE = "@media (prefers-reduced-motion: reduce) { * { animation: none !important; } }"


def card(w, h, label):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{label}">',
            f'<rect width="{w}" height="{h}" rx="18" fill="{BG}"/>']


# Hero A: leave-one-cohort-out, cycling through the four cohorts (12 s loop)
proc = load("11_multicohort_loco_composition_free/multicohort_loco.json")["nested_loco"]
COH = [("GSE39671", "GSE39671", "microarray · 130 pts"), ("GSE22762", "GSE22762", "microarray · 70 pts"),
       ("CLLMAP_ICGC", "CLL-map ICGC", "RNA-seq · 240 pts"), ("CLLMAP_DFCI", "CLL-map DFCI", "RNA-seq · 95 pts")]
W, H, CYC = 640, 400, 12
s = card(W, H, "Animation: each of four cohorts is held out in turn; a model trained on the other three scores it")
css = [f".flow {{ stroke-dasharray: 7 7; animation: fl 0.9s linear infinite; }} @keyframes fl {{ to {{ stroke-dashoffset: -14; }} }}"]
for k in range(4):
    a, b = 25 * k, 25 * (k + 1)
    kf = (f"0% {{ opacity: 0; }} {max(a, 0)}% {{ opacity: 0; }} {a + 2}% {{ opacity: 1; }} {b - 2}% {{ opacity: 1; }} {b}% {{ opacity: 0; }} 100% {{ opacity: 0; }}"
          if k else f"0% {{ opacity: 1; }} {b - 2}% {{ opacity: 1; }} {b}% {{ opacity: 0; }} 100% {{ opacity: 0; }}")
    css.append(f".ph{k} {{ opacity: 0; animation: p{k} {CYC}s linear infinite; }} @keyframes p{k} {{ {kf} }}")
s.append("<style>" + " ".join(css) + " " + REDUCE + " .ph0 { opacity: 1; }</style>")
s.append(f'<text x="32" y="44" {FONT} font-size="21" font-weight="700" fill="{TXT}">Leave-one-cohort-out validation</text>')
s.append(f'<text x="32" y="68" {FONT} font-size="13.5" fill="{MUTE}">Train on three cohorts · score the fourth · repeat for every cohort</text>')
TY = [100, 170, 240, 310]; TX, TW, TH = 32, 206, 56
for (key, nm, sub), y in zip(COH, TY):
    s.append(f'<rect x="{TX}" y="{y}" width="{TW}" height="{TH}" rx="10" fill="{PANEL}" stroke="#3a2c57"/>')
    s.append(f'<text x="{TX + 16}" y="{y + 24}" {FONT} font-size="15" font-weight="600" fill="{TXT}">{nm}</text>')
    s.append(f'<text x="{TX + 16}" y="{y + 43}" {FONT} font-size="12" fill="{MUTE}">{sub}</text>')
MX, MY, MW, MH = 300, 178, 132, 110
s.append(f'<rect x="{MX}" y="{MY}" width="{MW}" height="{MH}" rx="12" fill="{PANEL}" stroke="{TEAL}" stroke-width="1.5"/>')
for i, t in enumerate(("Ridge Cox", "1,000 genes", "strata = cohort")):
    s.append(f'<text x="{MX + MW / 2}" y="{MY + 38 + 22 * i}" text-anchor="middle" {FONT} font-size="{15 if i == 0 else 12.5}" '
             f'font-weight="{700 if i == 0 else 400}" fill="{TXT if i == 0 else SUB}">{t}</text>')
RX, RY, RW, RH = 470, 150, 142, 166
for k, (key, nm, sub) in enumerate(COH):
    y = TY[k]
    g = [f'<g class="ph{k}">', f'<rect x="{TX - 3}" y="{y - 3}" width="{TW + 6}" height="{TH + 6}" rx="12" fill="none" stroke="{ORANGE2}" stroke-width="2.5"/>',
         f'<text x="{TX + TW - 12}" y="{y + 24}" text-anchor="end" {FONT} font-size="11.5" font-weight="700" fill="{ORANGE2}">HELD OUT</text>']
    for j, yy in enumerate(TY):
        if j != k:
            g.append(f'<rect x="{TX - 3}" y="{yy - 3}" width="{TW + 6}" height="{TH + 6}" rx="12" fill="none" stroke="{TEAL}" stroke-width="1.5" opacity="0.8"/>')
            g.append(f'<path class="flow" d="M{TX + TW + 4},{yy + TH / 2} C{TX + TW + 40},{yy + TH / 2} {MX - 40},{MY + MH / 2} {MX - 2},{MY + MH / 2}" '
                     f'fill="none" stroke="{TEAL}" stroke-width="2"/>')
    g.append(f'<path class="flow" d="M{MX + MW + 2},{MY + MH / 2} L{RX - 4},{MY + MH / 2}" fill="none" stroke="{ORANGE2}" stroke-width="2.2"/>')
    g.append(f'<rect x="{RX}" y="{RY}" width="{RW}" height="{RH}" rx="12" fill="{PANEL}" stroke="{ORANGE2}" stroke-width="1.5"/>')
    g.append(f'<text x="{RX + RW / 2}" y="{RY + 30}" text-anchor="middle" {FONT} font-size="12.5" fill="{SUB}">scores unseen</text>')
    g.append(f'<text x="{RX + RW / 2}" y="{RY + 52}" text-anchor="middle" {FONT} font-size="14.5" font-weight="700" fill="{TXT}">{nm}</text>')
    g.append(f'<text x="{RX + RW / 2}" y="{RY + 108}" text-anchor="middle" {FONT} font-size="40" font-weight="800" fill="{ORANGE2}">{proc[key]["C"]:.2f}</text>')
    g.append(f'<text x="{RX + RW / 2}" y="{RY + 134}" text-anchor="middle" {FONT} font-size="12" fill="{MUTE}">held-out C-index</text>')
    g.append("</g>")
    s += g
s.append(f'<text x="32" y="{H - 18}" {FONT} font-size="11.5" fill="{MUTE}">Model choice also happens inside each rotation (nested). C-index: 0.5 = chance, 1 = perfect ranking.</text>')
s.append("</svg>")
(OUT / "hero_loco.svg").write_text("\n".join(s) + "\n")

# Hero B: Kaplan-Meier by held-out score tertile in CLL-map, curves drawing in (10 s loop)
rows = list(csv.DictReader(open(RESULTS / "13_robustness_composition_free" / "km_tertile_curves.csv")))
p_lr = load("13_robustness_composition_free/robustness.json")["km_logrank_p"]
X0, X1, Y0, Y1, TMAX = 78, 596, 112, 330, 15.0
sx = lambda t: X0 + (X1 - X0) * min(t, TMAX) / TMAX
sy = lambda v: Y1 - (Y1 - Y0) * v
s = card(W, H, "Animation: treatment-free probability by held-out expression-score tertile in CLL-map")
s.append("<style>.cv { stroke-dasharray: 1; stroke-dashoffset: 1; animation: dr 10s ease-in-out infinite; } "
         "@keyframes dr { 0% { stroke-dashoffset: 1; } 45% { stroke-dashoffset: 0; } 88% { stroke-dashoffset: 0; opacity: 1; } 96% { opacity: 0; } 100% { stroke-dashoffset: 1; opacity: 0; } } "
         ".lb { opacity: 0; animation: lb 10s ease-in-out infinite; } "
         "@keyframes lb { 0% { opacity: 0; } 40% { opacity: 0; } 50% { opacity: 1; } 88% { opacity: 1; } 96% { opacity: 0; } 100% { opacity: 0; } } "
         + REDUCE + " .cv { stroke-dashoffset: 0; } .lb { opacity: 1; }</style>")
s.append(f'<text x="32" y="44" {FONT} font-size="21" font-weight="700" fill="{TXT}">Who needs treatment sooner?</text>')
s.append(f'<text x="32" y="64" {FONT} font-size="13.5" fill="{MUTE}">CLL-map, 335 patients, each scored by a model that never saw their cohort</text>')
for v in (0, 0.25, 0.5, 0.75, 1.0):
    s.append(f'<line x1="{X0}" x2="{X1}" y1="{sy(v):.1f}" y2="{sy(v):.1f}" stroke="#2e2346" stroke-width="1"/>')
    s.append(f'<text x="{X0 - 10}" y="{sy(v) + 4:.1f}" text-anchor="end" {FONT} font-size="11.5" fill="{MUTE}">{int(v * 100)}%</text>')
for t in (0, 5, 10, 15):
    s.append(f'<text x="{sx(t):.1f}" y="{Y1 + 20}" text-anchor="middle" {FONT} font-size="11.5" fill="{MUTE}">{t}</text>')
s.append(f'<text x="{(X0 + X1) / 2}" y="{Y1 + 40}" text-anchor="middle" {FONT} font-size="12" fill="{SUB}">Years from sample</text>')
s.append(f'<text x="22" y="{(Y0 + Y1) / 2}" text-anchor="middle" transform="rotate(-90 22 {(Y0 + Y1) / 2})" {FONT} font-size="12" fill="{SUB}">Still untreated</text>')
for lab, col, delay in (("Low", BLUE2, 0), ("Intermediate", GREY, 0.25), ("High", RED, 0.5)):
    pts = [(float(r["time_years"]), float(r["survival"])) for r in rows if r["tertile"] == lab]
    n = next(r["n"] for r in rows if r["tertile"] == lab)
    d, prev = f"M{sx(0):.1f},{sy(1):.1f}", 1.0
    for t, v in pts:
        if t > TMAX:
            break
        d += f" H{sx(t):.1f} V{sy(v):.1f}"; prev = v
    d += f" H{sx(min(pts[-1][0], TMAX)):.1f}"
    s.append(f'<path class="cv" pathLength="1" d="{d}" fill="none" stroke="{col}" stroke-width="3.2" stroke-linejoin="round" style="animation-delay: {delay}s"/>')
    lx = {"Low": 80, "Intermediate": 238, "High": 432}[lab]
    s.append(f'<circle cx="{lx}" cy="86" r="5.5" fill="{col}"/>')
    s.append(f'<text x="{lx + 11}" y="90.5" {FONT} font-size="12.5" font-weight="700" fill="{col}">{lab} score (n {n})</text>')
mant, ex = f"{p_lr:.0e}".split("e")
s.append(f'<text class="lb" x="{X1}" y="{Y1 - 12}" text-anchor="end" {FONT} font-size="12.5" fill="{SUB}" style="animation-delay: 0.5s">log-rank p = {mant} × 10<tspan dy="-6" font-size="9">{int(ex)}</tspan></text>')
s.append("</svg>")
(OUT / "hero_km.svg").write_text("\n".join(s) + "\n")
print("written: hero_loco.svg, hero_km.svg")
