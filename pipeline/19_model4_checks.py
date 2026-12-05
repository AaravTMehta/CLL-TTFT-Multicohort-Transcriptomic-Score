"""Step 19 — Reviewer checks on the main model (Model 4). Post hoc (Dec 4, 2026).

A  Composition cut-off sensitivity. Step 15 drops genes whose average within-cohort |r| with a platelet, myeloid,
   erythroid or T/NK score is >= 0.4 (plus the marker genes). The whole nested leave-one-cohort-out procedure is
   rerun with cut-offs 0.3 and 0.5 (0.4 is step 11 --variant composition_free). Expression only; no outcomes in
   the gene filter.
B  Proportional hazards. Schoenfeld-residual tests (lifelines, rank time transform) for the held-out Model 4
   score in CLL-map, alone and with IGHV + genomics + age + sex (strata = cohort), and per cohort.
C  Paired comparison with Model 1. Same patients, paired bootstrap (resample patients within cohort, 2,000 draws)
   of C(Model 4 held-out) - C(Model 1 locked) in each cohort where both are independent, and pooled with
   cohort strata.
D  Gene biology of Model 4. Top genes by |weight|; ranks of known CLL prognostic genes; overlap with published
   signatures; share of the 50 top-weight genes that differ by IGHV status in CLL-map (Mann-Whitney, BH q < 0.05).
"""
import json
import warnings
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from cllttft.paths import RESULTS, CONFIG, step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_all, COHORTS
from cllttft.loco import MultiCohort
from cllttft.microarray import load_cohort
from cllttft.models import model1, model4
from cllttft.metrics import cindex, pair_counts
from cllttft import cllmap

warnings.filterwarnings("ignore")
require("gse39671_X_gene_aligned.tsv.gz", "gse22762_X_gene_aligned.tsv.gz", "participants.kpqxtc.tsv",
        "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
SEED, NBOOT = 20261204, 2000
OUT = step_dir("19_model4_checks")
S15 = RESULTS / "15_cell_composition"
NONTUMOUR = ["platelet", "myeloid", "erythroid", "T_NK"]
out = {}

# ================= A: cut-off sensitivity
DATA, clin, GENES, RAWVAR = load_all(include_cllmap=True)
c15 = json.loads((S15 / "cell_composition.json").read_text())
markers = c15["markers"]
nontumour_markers = {g for k in NONTUMOUR for g in markers[k]}
rs = []
for h in COHORTS:
    Z = DATA[h][0]
    C = pd.read_csv(S15 / f"composition_scores_{h}.csv", index_col=0).loc[Z.index, NONTUMOUR]
    Cz = (C - C.mean()) / C.std(ddof=0)
    rs.append(pd.DataFrame({k: (Z.values * Cz[k].values[:, None]).mean(0) for k in NONTUMOUR}, index=GENES))
r_avg = sum(rs) / len(rs)
ref = set(pd.read_csv(S15 / "genes_dropped.csv").gene)
out["A_cutoff_sensitivity"] = {}
for cut in (0.3, 0.4, 0.5):
    drop = set(r_avg.index[(r_avg.abs() >= cut).any(axis=1)]) | (nontumour_markers & set(GENES))
    if cut == 0.4:
        assert drop == ref, "step 15 gene filter not reproduced"
        nest = {h: v for h, v in json.loads((RESULTS / "11_multicohort_loco_composition_free" / "multicohort_loco.json")
                                             .read_text())["nested_loco"].items() if h in COHORTS}
    else:
        keep = [g for g in GENES if g not in drop]
        MC = MultiCohort({h: (DATA[h][0][keep], DATA[h][1]) for h in COHORTS}, {h: RAWVAR[h][keep] for h in COHORTS})
        nest = {h: MC.nested(h)[0] for h in COHORTS}
    out["A_cutoff_sensitivity"][f"r_{cut}"] = {
        "n_genes_dropped": len(drop), "n_genes_kept": len(GENES) - len(drop),
        "nested": {h: {k: nest[h][k] for k in ("chosen", "C", "ci")} for h in COHORTS},
        "mean_C": float(np.mean([nest[h]["C"] for h in COHORTS]))}
    print(f"A cut {cut}: dropped {len(drop):4d}; " + "  ".join(f"{h} {nest[h]['C']:.3f}" for h in COHORTS))

# ================= held-out Model 4 and locked Model 1 scores on the same patients
def zc(df):
    sd = df.std(ddof=0).replace(0, np.nan)
    return ((df - df.mean()) / sd).fillna(0.0)

m1 = model1()
X = {}
for n in ("gse39671", "gse22762"):
    x, y = load_cohort(n); X[n.upper()] = (x, y[["time_years", "event"]])
Xc = cllmap.log2tpm_all_genes_sum(clin.index)
for k in ("ICGC", "DFCI"):
    ids = clin.index[clin.cohort == k]
    X[f"CLLMAP_{k}"] = (Xc.loc[ids], clin.loc[ids, ["time_years", "event"]])
SC = {}
for h, (x, y) in X.items():
    g = [k for k in m1.index if k in x.columns]
    s1 = pd.Series(zc(x[g]).values @ m1.loc[g, "weight"].values, index=x.index)
    s4 = pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_{h}.csv", index_col=0).risk.loc[x.index]
    SC[h] = pd.DataFrame({"m4": s4, "m1": s1, "t": y.time_years, "e": y.event})

# ================= B: proportional hazards
c = clin.copy()
c["score"] = pd.concat([SC["CLLMAP_ICGC"].m4, SC["CLLMAP_DFCI"].m4]).reindex(c.index)
c["score_z"] = c.groupby("cohort").score.transform(lambda s: (s - s.mean()) / s.std())
cov = ["score_z", "U_CLL", "TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut", "age", "male"]


def ph(d, cols):
    cph = CoxPHFitter().fit(d[cols + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])
    t = proportional_hazard_test(cph, d[cols + ["time_years", "event", "cohort"]], time_transform="rank").summary
    return {k: {"chi2": float(t.loc[k, "test_statistic"]), "p": float(t.loc[k, "p"])} for k in cols}, int(len(d))


B = {}
d = c[cov + ["time_years", "event", "cohort"]].dropna()
B["cllmap_score_alone"], B["n_alone"] = ph(c.dropna(subset=["score_z"]), ["score_z"])
B["cllmap_multivariable"], B["n_multivariable"] = ph(d, cov)
for h, s in SC.items():
    dd = pd.DataFrame({"score_z": (s.m4 - s.m4.mean()) / s.m4.std(), "time_years": s.t, "event": s.e, "cohort": 0})
    B[f"{h}_score_alone"] = ph(dd, ["score_z"])[0]["score_z"]
out["B_proportional_hazards"] = B
print("B PH p (score, CLL-map alone / multivariable):", round(B["cllmap_score_alone"]["score_z"]["p"], 3),
      round(B["cllmap_multivariable"]["score_z"]["p"], 3), "| per cohort:",
      {h: round(B[f'{h}_score_alone']['p'], 3) for h in SC})

# ================= C: paired Model 4 vs Model 1
rng = np.random.default_rng(SEED)
C_ = {}
INDEP = ["GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI"]          # Model 1 was trained on GSE39671
idx = {h: [rng.integers(0, len(SC[h]), len(SC[h])) for _ in range(NBOOT)] for h in INDEP}


def pooled(parts):
    tot = sum(pair_counts(s.t.values, s.e.values, s[col].values) for s, col in parts)   # concordant, discordant, tied
    return (tot[0] + 0.5 * tot[2]) / tot.sum()


for h in INDEP:
    s = SC[h]
    c4, c1 = cindex(s.t, s.e, s.m4), cindex(s.t, s.e, s.m1)
    diffs = np.array([cindex(s.t.values[i], s.e.values[i], s.m4.values[i]) - cindex(s.t.values[i], s.e.values[i], s.m1.values[i])
                      for i in idx[h]])
    C_[h] = {"n": len(s), "C_model4_heldout": c4, "C_model1": c1, "diff": c4 - c1,
             "ci": [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))], "p_two_sided": float(min(1, 2 * min((diffs <= 0).mean(), (diffs >= 0).mean()))),
             "spearman_m4_m1": float(s.m4.corr(s.m1, method="spearman"))}
pd_ = pooled([(SC[h], "m4") for h in INDEP]) - pooled([(SC[h], "m1") for h in INDEP])
pdiffs = np.array([pooled([(SC[h].iloc[idx[h][b]], "m4") for h in INDEP]) - pooled([(SC[h].iloc[idx[h][b]], "m1") for h in INDEP])
                   for b in range(NBOOT)])
C_["pooled_stratified"] = {"cohorts": INDEP, "diff": float(pd_), "ci": [float(np.percentile(pdiffs, 2.5)), float(np.percentile(pdiffs, 97.5))],
                           "p_two_sided": float(min(1, 2 * min((pdiffs <= 0).mean(), (pdiffs >= 0).mean())))}
out["C_paired_model4_vs_model1"] = C_
for h, v in C_.items():
    print(f"C {h:18s} diff {v['diff']:+.3f} ({v['ci'][0]:+.3f} to {v['ci'][1]:+.3f})")

# ================= D: gene biology
w = model4().weight
rank = w.abs().rank(ascending=False).astype(int)
KNOWN = ["ZAP70", "LPL", "CRY1", "NRIP1", "TLE1", "CD6", "SEPTIN10", "SEPT10", "ADAM29", "CD38", "CLLU1", "MYC", "EGR2",
         "NOTCH1", "BCL2", "IGF1R", "SF3B1", "ATM", "TP53", "LAG3", "KANK2", "ZNF667", "FMOD", "CHST2", "COBLL1", "SOWAHC"]
known = {g: {"rank": int(rank[g]), "weight": float(w[g])} for g in KNOWN if g in w.index}
SIGS = {k: v for k, v in json.loads((CONFIG / "published_signatures.json").read_text()).items() if not k.startswith("_")}
pub = json.loads((RESULTS / "18_published_signatures" / "published_signatures.json").read_text())["weights_used"]
overlap = {k: {"n_signature": len(v), "in_model4": sorted(set(v) & set(w.index)),
               "in_model4_top100": sorted(set(v) & set(rank[rank <= 100].index))} for k, v in pub.items()}
top = rank.sort_values().index[:50]
xi = cllmap.log2tpm_for_genes(clin.index, list(top))[0]
lab = clin.IGHV_mut
pv = {}
for g in top:
    if g in xi.columns:
        a, b = xi.loc[lab == "mutated", g].dropna(), xi.loc[lab == "unmutated", g].dropna()
        pv[g] = mannwhitneyu(a, b).pvalue
p_ = pd.Series(pv).sort_values(); m = len(p_)
q = pd.Series(np.minimum.accumulate((p_ * m / np.arange(1, m + 1)).values[::-1])[::-1].clip(max=1), index=p_.index)  # Benjamini-Hochberg
out["D_gene_biology"] = {
    "n_genes": int(len(w)), "top25": [{"gene": g, "weight": float(w[g]), "direction": "earlier treatment" if w[g] > 0 else "later treatment"}
                                      for g in rank.sort_values().index[:25]],
    "known_cll_genes": known, "known_cll_genes_absent": {g: ("removed as composition-linked" if g in ref else "shared, not among the 1,000 selected" if g in GENES
                                   else "not in the 10,668 genes shared by all four cohorts") for g in KNOWN if g not in w.index},
    "overlap_published": overlap,
    "top50_ighv_associated": {"n_tested": int(len(q)), "n_q_lt_0.05": int((q < 0.05).sum()), "genes": sorted(q.index[q < 0.05])},
    "weight_share_top100": float(w.abs()[rank <= 100].sum() / w.abs().sum())}
pd.DataFrame({"gene": w.index, "weight": w.values, "rank_abs": rank.values}).sort_values("rank_abs").to_csv(OUT / "model4_genes_ranked.csv", index=False)
print("D top10:", list(rank.sort_values().index[:10]), "| known in model:", {g: v["rank"] for g, v in known.items()},
      "| top50 IGHV-assoc:", out["D_gene_biology"]["top50_ighv_associated"]["n_q_lt_0.05"], "/", len(q))
write_json("19_model4_checks", "model4_checks.json", out)
