"""Step 19 — Sensitivity and robustness checks on the main model (Model 4). Post hoc (Dec 4, 2026).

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
E  Locked specification. The nested procedure (A-C, steps 11-18) lets the training cohorts choose among 16
   configurations, so a held-out cohort is not always scored by Model 4's configuration (uni_1000_p1). Here
   uni_1000_p1 itself is fit on three cohorts and scores the fourth (plain LOCO of the locked specification;
   slightly optimistic because the specification was chosen with all four cohorts). Held-out C, CLL-map adjusted
   HR, within-IGHV C (cohort-stratified) and the paired comparison with Model 1 are repeated on these scores.
F  Random-gene null for the multicohort fit: 1,000 random sets of 1,000 composition-filtered genes, each fit (ridge
   Cox, penalizer 1, cohort strata) on three cohorts and scored on the fourth. Percentile of the locked
   specification's held-out C.
G  Likelihood-ratio tests in CLL-map (strata = cohort): the full genomic panel (IGHV, 12 lesions/mutations, age,
   sex) added to the held-out score, and the held-out score added to the panel.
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
from cllttft.harmonize import load_all, load_variant, COHORTS
from cllttft.loco import MultiCohort
from cllttft.microarray import load_cohort
from cllttft.models import model1, model4
from cllttft.metrics import cindex, pair_counts, cindex_stratified
from cllttft.cox import ridge_cox_strat
from scipy.stats import chi2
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

# ================= E: locked specification (uni_1000_p1) in plain LOCO
DV, _, GV, RV = load_variant("composition_free")
MV = MultiCohort(DV, RV)
plain = json.loads((RESULTS / "11_multicohort_loco_composition_free" / "multicohort_loco.json").read_text())["plain_loco"]["uni_1000_p1"]
E_ = {"config": "uni_1000_p1", "per_cohort": {}}
LK = {}
for h in COHORTS:
    risk = MV.fit(("uni", 1000, 1.0), [n for n in COHORTS if n != h])(DV[h][0].values)
    LK[h] = pd.Series(risk, index=DV[h][0].index, name="risk")
    LK[h].to_csv(OUT / f"heldout_risk_locked_spec_{h}.csv", float_format="%.10g")
    y = DV[h][1]; T_, Ev = y.time_years.values, y.event.values
    r2 = np.random.default_rng(SEED)
    bs = [cindex(T_[i], Ev[i], risk[i]) for i in (r2.integers(0, len(T_), len(T_)) for _ in range(1000))]
    Cl = cindex(T_, Ev, risk)
    assert abs(Cl - plain[h]) < 1e-9, "plain LOCO of step 11 not reproduced"
    E_["per_cohort"][h] = {"C": Cl, "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                           "C_nested_procedure": out["A_cutoff_sensitivity"]["r_0.4"]["nested"][h]["C"],
                           "config_chosen_by_nested_procedure": out["A_cutoff_sensitivity"]["r_0.4"]["nested"][h]["chosen"],
                           "spearman_with_procedure_score": float(LK[h].corr(SC[h].m4.loc[LK[h].index], method="spearman"))}
E_["mean_C"] = float(np.mean([v["C"] for v in E_["per_cohort"].values()]))
E_["mean_C_nested_procedure"] = float(np.mean([v["C_nested_procedure"] for v in E_["per_cohort"].values()]))

def cllmap_block(scorecol):
    cc = clin.copy()
    cc["s"] = pd.concat([scorecol["CLLMAP_ICGC"], scorecol["CLLMAP_DFCI"]]).reindex(cc.index)
    cc["score_z"] = cc.groupby("cohort").s.transform(lambda v: (v - v.mean()) / v.std())
    d = cc[cov + ["time_years", "event", "cohort"]].dropna()
    sm = CoxPHFitter().fit(d, "time_years", "event", strata=["cohort"]).summary.loc["score_z"]
    res = {"HR_adj": [float(sm["exp(coef)"]), float(sm["exp(coef) lower 95%"]), float(sm["exp(coef) upper 95%"])], "p_adj": float(sm["p"]), "n": int(len(d))}
    for lab in ("mutated", "unmutated"):
        g = cc[(cc.IGHV_mut == lab) & cc.score_z.notna()]
        res[f"C_within_{lab}_stratified"] = float(cindex_stratified(g.time_years, g.event, g.score_z, g.cohort))
        res[f"n_{lab}"] = int(len(g))
    # G: likelihood-ratio tests
    gp = [x for x in cllmap.GENOMIC_PANEL]
    dd = cc[gp + ["score_z", "time_years", "event", "cohort"]].dropna()
    ll = lambda cols: CoxPHFitter().fit(dd[cols + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"]).log_likelihood_
    l_s, l_g, l_sg = ll(["score_z"]), ll(gp), ll(gp + ["score_z"])
    res["LR_panel_given_score"] = {"chi2": float(2 * (l_sg - l_s)), "df": len(gp), "p": float(chi2.sf(2 * (l_sg - l_s), len(gp))), "n": int(len(dd))}
    res["LR_score_given_panel"] = {"chi2": float(2 * (l_sg - l_g)), "df": 1, "p": float(chi2.sf(2 * (l_sg - l_g), 1))}
    return res

E_["cllmap_locked_spec"] = cllmap_block(LK)
E_["cllmap_nested_procedure"] = cllmap_block({h: SC[h].m4 for h in ("CLLMAP_ICGC", "CLLMAP_DFCI")})
for h in INDEP:
    SC[h]["lk"] = LK[h].loc[SC[h].index]
pair = {}
for h in INDEP:
    s = SC[h]
    diffs = np.array([cindex(s.t.values[i], s.e.values[i], s.lk.values[i]) - cindex(s.t.values[i], s.e.values[i], s.m1.values[i]) for i in idx[h]])
    pair[h] = {"diff": cindex(s.t, s.e, s.lk) - cindex(s.t, s.e, s.m1), "ci": [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]}
pdl = np.array([pooled([(SC[h].iloc[idx[h][b]], "lk") for h in INDEP]) - pooled([(SC[h].iloc[idx[h][b]], "m1") for h in INDEP]) for b in range(NBOOT)])
pair["pooled_stratified"] = {"diff": float(pooled([(SC[h], "lk") for h in INDEP]) - pooled([(SC[h], "m1") for h in INDEP])),
                             "ci": [float(np.percentile(pdl, 2.5)), float(np.percentile(pdl, 97.5))]}
E_["paired_vs_model1"] = pair
out["E_locked_specification"] = E_
print("E locked spec C:", {h: round(v["C"], 3) for h, v in E_["per_cohort"].items()}, "mean", round(E_["mean_C"], 3),
      "| HR adj", round(E_["cllmap_locked_spec"]["HR_adj"][0], 2), "| M-CLL C", round(E_["cllmap_locked_spec"]["C_within_mutated_stratified"], 3),
      "| pooled vs M1", round(pair["pooled_stratified"]["diff"], 3), [round(x, 3) for x in pair["pooled_stratified"]["ci"]])
print("G LR panel|score p", E_["cllmap_locked_spec"]["LR_panel_given_score"]["p"], "score|panel p", E_["cllmap_locked_spec"]["LR_score_given_panel"]["p"])

# ================= F: random-gene null
NNULL = 1000
rngF = np.random.default_rng([SEED, 6])
stk = {h: MV.stack([n for n in COHORTS if n != h]) for h in COHORTS}
null = {h: [] for h in COHORTS}
for _ in range(NNULL):
    g_ = rngF.choice(len(GV), 1000, replace=False)
    for h in COHORTS:
        Z, T, Ev, S = stk[h]
        b = ridge_cox_strat(Z[:, g_], T, Ev, S, 1.0)
        y = DV[h][1]
        null[h].append(cindex(y.time_years.values, y.event.values, DV[h][0].values[:, g_] @ b))
out["F_random_gene_null"] = {"n_draws": NNULL, "genes_per_set": 1000, "pool": len(GV), "per_cohort": {
    h: {"C_locked_spec": E_["per_cohort"][h]["C"], "null_mean": float(np.mean(null[h])), "null_p95": float(np.percentile(null[h], 95)),
        "percentile": float(100 * np.mean(np.array(null[h]) < E_["per_cohort"][h]["C"])),
        "empirical_p": float((1 + np.sum(np.array(null[h]) >= E_["per_cohort"][h]["C"])) / (NNULL + 1))} for h in COHORTS}}
print("F null:", {h: (round(v["null_mean"], 3), round(v["percentile"], 1)) for h, v in out["F_random_gene_null"]["per_cohort"].items()})
write_json("19_model4_checks", "model4_checks.json", out)
