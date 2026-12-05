"""Step 15 — Is the multicohort score driven by sample cell composition? (post hoc, Dec 4, 2026)

Why: Model 3's top genes include platelet (PF4, PPBP, RGS18, NRGN) and myeloid genes, and cohorts differ in cell
source (GSE39671 >90% CLL cells; GSE22762 unselected PBMC). Non-tumour content could track leukemic burden.

Fixed BEFORE looking at any composition result (marker sets from standard blood-cell marker panels):
  platelet  PF4 PPBP GP9 ITGA2B TUBB1 GNG11 CLU SPARC TREML1 GP1BB
  myeloid   CD14 LYZ S100A8 S100A9 S100A12 FCN1 CSF1R VCAN CD68 CST3
  erythroid HBB HBA1 HBA2 HBD ALAS2 CA1 SLC4A1 AHSP
  T/NK      CD3D CD3E CD3G CD2 CD247 IL7R NKG7 GNLY GZMA KLRD1
  B/CLL     CD19 MS4A1 CD79A CD79B CD22 PAX5 FCER2 BLK          (tumour-cell content)
  prolif.   MKI67 TOP2A CCNB1 CDK1 BUB1 TYMS MCM2 PCNA          (descriptive)
Score = mean of within-cohort z-scores of the marker genes measured in that cohort (full gene set of each
cohort, not only the 10,668 shared genes; CLL-map genes mapped with the locked-model scoring rule).
Decision rule (Strategy Reassessment, Dec 2): adjustment for the four non-tumour scores lowering the held-out
C by >= 0.03 = composition contributes; >= 0.05 = composition is a major driver.

Analyses (held-out scores from step 11's nested LOCO, so no cohort scores itself):
  A  composition score C alone, and Spearman correlation with the held-out score, per cohort
  B  C of the held-out score before vs after removing the part explained by the four non-tumour scores
     (within-cohort linear regression residual); HR per SD before/after adjustment (Cox, per cohort)
  C  composition-filtered rerun: drop marker genes and every gene whose average within-cohort |r| with any
     non-tumour score is >= 0.4 (expression only, no outcomes), then repeat step 11's nested LOCO unchanged
  D  share of Model 3's total |weight| carried by the genes dropped in C
  E  CLL-map (n 333): Cox of the held-out score adjusted for IGHV + genomics + age + sex (step 13 model) AND the
     four non-tumour composition scores, stratified by cohort; also for the filtered-rerun held-out score
Interpretation note (added after seeing A): composition scores are themselves prognostic (more non-CLL cells ->
later treatment), consistent with lower leukemic burden; adjustment therefore removes a real (burden) signal,
not only an artifact.
"""
import warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from cllttft.paths import RESULTS, MODELS, step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_all, COHORTS
from cllttft.microarray import load_cohort
from cllttft import cllmap
from cllttft.metrics import cindex
from cllttft.loco import MultiCohort

warnings.filterwarnings("ignore")
require("gse39671_X_gene_aligned.tsv.gz", "gse22762_X_gene_aligned.tsv.gz", "participants.kpqxtc.tsv",
        "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
MARKERS = {
    "platelet": "PF4 PPBP GP9 ITGA2B TUBB1 GNG11 CLU SPARC TREML1 GP1BB",
    "myeloid": "CD14 LYZ S100A8 S100A9 S100A12 FCN1 CSF1R VCAN CD68 CST3",
    "erythroid": "HBB HBA1 HBA2 HBD ALAS2 CA1 SLC4A1 AHSP",
    "T_NK": "CD3D CD3E CD3G CD2 CD247 IL7R NKG7 GNLY GZMA KLRD1",
    "B_CLL": "CD19 MS4A1 CD79A CD79B CD22 PAX5 FCER2 BLK",
    "proliferation": "MKI67 TOP2A CCNB1 CDK1 BUB1 TYMS MCM2 PCNA",
}
MARKERS = {k: v.split() for k, v in MARKERS.items()}
NONTUMOUR = ["platelet", "myeloid", "erythroid", "T_NK"]
R_CUT, OUT = 0.4, step_dir("15_cell_composition")

DATA, clin, GENES, RAWVAR = load_all(include_cllmap=True)
all_markers = sorted({g for v in MARKERS.values() for g in v})

# ---- composition scores from each cohort's full gene set
full = {}
for n in ("gse39671", "gse22762"):
    X, _ = load_cohort(n); full[n.upper()] = X
Xm, _ = cllmap.log2tpm_for_genes(clin.index, all_markers)
for c in ("ICGC", "DFCI"):
    full[f"CLLMAP_{c}"] = Xm.loc[clin.index[clin.cohort == c]]
comp, coverage = {}, {}
for h in COHORTS:
    X = full[h].loc[DATA[h][0].index]
    cols = {}
    for k, genes in MARKERS.items():
        g = [x for x in genes if x in X.columns and X[x].std() > 0]
        coverage.setdefault(k, {})[h] = len(g)
        Z = (X[g] - X[g].mean()) / X[g].std(ddof=0)
        cols[k] = Z.mean(axis=1)
    comp[h] = pd.DataFrame(cols)
    comp[h].to_csv(OUT / f"composition_scores_{h}.csv", float_format="%.10g")

out = {"markers": MARKERS, "marker_coverage": coverage, "r_cut": R_CUT, "per_cohort": {}}

# ---- A + B: held-out score vs composition
for h in COHORTS:
    y = DATA[h][1]; T, E = y.time_years.values, y.event.values
    s = pd.read_csv(RESULTS / "11_multicohort_loco" / f"heldout_risk_{h}.csv", index_col=0).risk.loc[y.index]
    sz = (s - s.mean()) / s.std()
    C = comp[h].loc[y.index]
    A = np.c_[np.ones(len(C)), C[NONTUMOUR].values]
    resid = sz.values - A @ np.linalg.lstsq(A, sz.values, rcond=None)[0]
    r2 = 1 - resid.var() / sz.values.var()
    df = C[NONTUMOUR].assign(score=sz.values, t=T, e=E)
    hr_raw = CoxPHFitter().fit(df[["score", "t", "e"]], "t", "e")
    hr_adj = CoxPHFitter().fit(df, "t", "e")
    res = {"n": int(len(y)), "events": int(E.sum()),
           "C_heldout_score": cindex(T, E, sz.values),
           "C_after_removing_composition": cindex(T, E, resid),
           "R2_score_explained_by_composition": float(r2),
           "HR_per_SD_unadjusted": [float(np.exp(hr_raw.params_["score"])), *map(float, np.exp(hr_raw.confidence_intervals_.loc["score"]))],
           "HR_per_SD_adjusted": [float(np.exp(hr_adj.params_["score"])), *map(float, np.exp(hr_adj.confidence_intervals_.loc["score"]))],
           "p_adjusted": float(hr_adj.summary.loc["score", "p"]),
           "composition": {k: {"C_alone": cindex(T, E, C[k].values),
                               "spearman_with_score": float(pd.Series(C[k].values).corr(pd.Series(sz.values), method="spearman"))}
                           for k in MARKERS}}
    res["delta_C"] = res["C_heldout_score"] - res["C_after_removing_composition"]
    out["per_cohort"][h] = res
    print(f"{h:12s} C {res['C_heldout_score']:.3f} -> {res['C_after_removing_composition']:.3f} (dC {res['delta_C']:+.3f}); "
          f"R2 {r2:.2f}; HR {res['HR_per_SD_unadjusted'][0]:.2f} -> {res['HR_per_SD_adjusted'][0]:.2f}")

# ---- C: composition-filtered rerun of step 11
rs = []
for h in COHORTS:
    Z = DATA[h][0]; C = comp[h].loc[Z.index, NONTUMOUR]
    Cz = (C - C.mean()) / C.std(ddof=0)
    rs.append(pd.DataFrame({k: (Z.values * Cz[k].values[:, None]).mean(0) for k in NONTUMOUR}, index=GENES))  # Pearson r (z * z mean)
r_avg = sum(rs) / len(rs)
drop = sorted(set(r_avg.index[(r_avg.abs() >= R_CUT).any(axis=1)]) | (set(all_markers) - set(MARKERS["B_CLL"]) - set(MARKERS["proliferation"])) & set(GENES))
keep = [g for g in GENES if g not in set(drop)]
pd.Series(drop, name="gene").to_csv(OUT / "genes_dropped.csv", index=False)
data_f = {h: (DATA[h][0][keep], DATA[h][1]) for h in COHORTS}
MC = MultiCohort(data_f, {h: RAWVAR[h][keep] for h in COHORTS})
out["filtered_rerun"] = {"n_genes_dropped": len(drop), "n_genes_kept": len(keep), "nested": {}}
for h in COHORTS:
    nest, _ = MC.nested(h)
    out["filtered_rerun"]["nested"][h] = nest | {"C_original_step11": out["per_cohort"][h]["C_heldout_score"]}
    print(f"filtered nested {h:12s} chose {nest['chosen']:12s} C {nest['C']:.3f} (original {out['per_cohort'][h]['C_heldout_score']:.3f})")

# ---- D: Model 3 weight share on dropped genes
w = pd.read_csv(MODELS / "model3_locked" / "model3_locked_weights.csv").set_index("gene").weight
out["model3_weight_share_on_dropped_genes"] = float(w[w.index.isin(drop)].abs().sum() / w.abs().sum())
out["model3_genes_dropped"] = sorted(w.index[w.index.isin(drop)])

# ---- E: CLL-map, adjusted for IGHV + genomics + composition
from cllttft.cllmap import GENOMIC_PANEL  # noqa: E402
filt_risk = {}
for h in ("CLLMAP_ICGC", "CLLMAP_DFCI"):
    _, filt_risk[h] = MC.nested(h)
cov = ["U_CLL", "TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut", "age", "male"]
rows = []
for h in ("CLLMAP_ICGC", "CLLMAP_DFCI"):
    ids = DATA[h][0].index
    s0 = pd.read_csv(RESULTS / "11_multicohort_loco" / f"heldout_risk_{h}.csv", index_col=0).risk.loc[ids]
    s1 = filt_risk[h].loc[ids]
    rows.append(clin.loc[ids, cov + ["time_years", "event", "cohort"]]
                .assign(score=(s0 - s0.mean()) / s0.std(), score_filtered=(s1 - s1.mean()) / s1.std())
                .join(comp[h].loc[ids, NONTUMOUR]))
d = pd.concat(rows).dropna()
out["cllmap_adjusted"] = {"n": int(len(d)), "events": int(d.event.sum())}
for lab, sc in (("original_score", "score"), ("filtered_score", "score_filtered")):
    for adj, cols in (("genomics", cov), ("genomics_plus_composition", cov + NONTUMOUR)):
        f = CoxPHFitter().fit(d[[sc] + cols + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])
        out["cllmap_adjusted"][f"{lab}__{adj}"] = {"HR": float(np.exp(f.params_[sc])), "ci": list(map(float, np.exp(f.confidence_intervals_.loc[sc]))),
                                                     "p": float(f.summary.loc[sc, "p"])}
        print(f"CLL-map {lab:15s} adj {adj:26s} HR {np.exp(f.params_[sc]):.2f} p {f.summary.loc[sc, 'p']:.1e}")

# ---- verdict by the pre-specified rule
dC = {h: out["per_cohort"][h]["delta_C"] for h in COHORTS}
worst = max(dC.values())
out["verdict"] = ("major driver" if worst >= 0.05 else "contributes" if worst >= 0.03 else "not a material driver") + \
                 f" (largest C drop after adjustment {worst:+.3f}, in {max(dC, key=dC.get)})"
print("weight share on dropped genes:", round(out["model3_weight_share_on_dropped_genes"], 3)); print("VERDICT:", out["verdict"])
write_json("15_cell_composition", "cell_composition.json", out)
