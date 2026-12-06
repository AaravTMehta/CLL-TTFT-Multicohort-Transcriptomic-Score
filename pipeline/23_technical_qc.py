"""Step 23 — Technical QC and sensitivity checks a statistical reviewer would ask for (post hoc, Dec 5, 2026).

No model is refitted on expression; Model 4 held-out scores come from step 11 (procedure, composition-filtered) and
step 19 E (locked specification). Directions of single genes are fixed from the literature before looking.

A  Single known genes vs Model 4. LPL, ZAP70, CLLU1, CD38 (higher = earlier treatment) and ADAM29 (higher = later
   treatment), plus a fixed two-gene IGHV surrogate (mean z of LPL and ZAP70). SEPTIN10 was in the first draft with
   "higher = later treatment"; a test run gave C < 0.5 in every cohort, and its direction could not be confirmed from a
   source (Kienle 2010, Haematologica, doi 10.3324/haematol.2009.010298, abstract only). It was dropped rather than
   flipped after seeing the data. The comparator used for the test is the one with the highest mean C across cohorts,
   which favours the comparator. Harrell C per held-out
   cohort (each cohort's full gene matrix, z-scored within cohort, no fitting). Paired patient bootstrap (2,000) of
   Model 4 minus the best single comparator per cohort, and pooled over cohorts (cohort-stratified C).
B  Censoring-robust discrimination. Follow-up differs between cohorts (median 3-10 y), and Harrell's C depends on the
   censoring pattern. Uno's IPCW C truncated at tau = 3 y and 5 y (tau used only if >= 10 events before it), next to
   Harrell's C truncated at the same tau.
C  Sample sex QC (CLL-map). Recorded sex vs XIST and RPS4Y1 expression; mismatches flag possible sample swaps.
   Sensitivity: held-out C and adjusted HR (IGHV + 12 lesions/mutations + age + sex) without mismatched samples.
   GEO cohorts (sex not recorded): expression-inferred sex (RPS4Y1 > XIST on log2 scale), reported only.
D  Duplicate-profile QC. Pairwise Pearson r over the 2,000 most variable shared genes (within-cohort z): within each
   cohort, and between the two U133 Plus 2 cohorts (GSE39671, GSE22762) to look for patients in both.
E  Missing-data accounting for the CLL-map multivariable models (complete-case analysis).
F  Seed stability of the CV comparisons in step 22 A (IGHV + expression cluster with vs without the score):
   20 different seed sets for the 10 x 5-fold CV, point estimates of delta C. EXPLORATORY: more seeds leave step 22 A's
   dependency (scores generated before the splits) in place; see the fully nested step 24.
"""
import json
import warnings
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sksurv.metrics import concordance_index_ipcw, concordance_index_censored
from lifelines import CoxPHFitter
from cllttft.paths import RESULTS, write_json
from cllttft.inputs import require
from cllttft import cllmap
from cllttft.cllmap import cohort, GENOMIC_PANEL
from cllttft.harmonize import load_all, COHORTS
from cllttft.microarray import load_cohort
from cllttft.metrics import cindex, cindex_stratified
from cllttft.validation import ridge_cox, standardise, impute_train_median

warnings.filterwarnings("ignore")
require("participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz",
        "gse39671_X_gene_aligned.tsv.gz", "gse22762_X_gene_aligned.tsv.gz")
SEED, B = 20261204, 2000
out = {}

data, clin, genes, rawvar = load_all()
P = RESULTS / "11_multicohort_loco_composition_free"
L = RESULTS / "19_model4_checks"
score = {h: pd.read_csv(P / f"heldout_risk_{h}.csv", index_col=0).risk for h in COHORTS}
lock = {h: pd.read_csv(L / f"heldout_risk_locked_spec_{h}.csv", index_col=0).risk for h in COHORTS}
for h in COHORTS:
    assert score[h].index.equals(data[h][1].index) and lock[h].index.equals(data[h][1].index), h

# ================= A: single known genes
SIGN = {"LPL": 1, "ZAP70": 1, "CLLU1": 1, "CD38": 1, "ADAM29": -1}
A = {"directions": SIGN, "per_cohort": {}, "genes_missing": {}}
comps = {}
# single genes come from each cohort's full gene matrix (several are not in the 4-cohort shared gene set),
# z-scored within cohort
raw_geo = {h: load_cohort(h.lower())[0] for h in ("GSE39671", "GSE22762")}
cm_ids = clin.index
raw_cm, _ = cllmap.log2tpm_for_genes(cm_ids, list(SIGN) + ["XIST", "RPS4Y1", "DDX3Y", "KDM5D"])


def full_genes(h, genes):
    X = raw_geo[h] if h in raw_geo else raw_cm.loc[data[h][1].index]
    X = X.loc[data[h][1].index]
    keep = [g for g in genes if g in X.columns and X[g].std() > 0]
    return (X[keep] - X[keep].mean()) / X[keep].std(ddof=0)


for h in COHORTS:
    Z = full_genes(h, list(SIGN)); y = data[h][1]
    T, E = y.time_years.values, y.event.values
    cand = {g: s * Z[g].values for g, s in SIGN.items() if g in Z.columns}
    A["genes_missing"][h] = [g for g in SIGN if g not in Z.columns]
    if {"LPL", "ZAP70"} <= set(Z.columns):
        cand["LPL+ZAP70"] = (Z["LPL"].values + Z["ZAP70"].values) / 2
    cand["Model4_procedure"] = score[h].values
    cand["Model4_locked"] = lock[h].values
    comps[h] = (T, E, cand)
    A["per_cohort"][h] = {k: float(cindex(T, E, v)) for k, v in cand.items()}
# best single comparator chosen by pooled C across cohorts (one comparator for all, so the test is not tuned per cohort)
single = [k for k in comps[COHORTS[0]][2] if not k.startswith("Model4") and all(k in comps[h][2] for h in COHORTS)]
pooled = {k: float(np.mean([A["per_cohort"][h][k] for h in COHORTS])) for k in single}
best = max(pooled, key=pooled.get)
A["best_single_by_mean_C"] = {"comparator": best, "mean_C": pooled[best]}
rng = np.random.default_rng(SEED)
diffs = {h: [] for h in COHORTS}; pooled_d = []
idxs = {h: [rng.integers(0, len(comps[h][0]), len(comps[h][0])) for _ in range(B)] for h in COHORTS}
for b in range(B):
    Tp, Ep, Mp, Sp, Gp = [], [], [], [], []
    for j, h in enumerate(COHORTS):
        T, E, cand = comps[h]; i = idxs[h][b]
        diffs[h].append(cindex(T[i], E[i], cand["Model4_procedure"][i]) - cindex(T[i], E[i], cand[best][i]))
        Tp.append(T[i]); Ep.append(E[i]); Mp.append(cand["Model4_procedure"][i]); Gp.append(cand[best][i]); Sp.append(np.full(len(i), j))
    Tp, Ep, Mp, Gp, Sp = map(np.concatenate, (Tp, Ep, Mp, Gp, Sp))
    pooled_d.append(cindex_stratified(Tp, Ep, Mp, Sp) - cindex_stratified(Tp, Ep, Gp, Sp))
Tall = np.concatenate([comps[h][0] for h in COHORTS]); Eall = np.concatenate([comps[h][1] for h in COHORTS])
Sall = np.concatenate([np.full(len(comps[h][0]), j) for j, h in enumerate(COHORTS)])
Mall = np.concatenate([comps[h][2]["Model4_procedure"] for h in COHORTS]); Gall = np.concatenate([comps[h][2][best] for h in COHORTS])
A["model4_minus_best_single"] = {h: {"diff": A["per_cohort"][h]["Model4_procedure"] - A["per_cohort"][h][best],
                                     "ci": [float(np.percentile(diffs[h], 2.5)), float(np.percentile(diffs[h], 97.5))]} for h in COHORTS}
A["model4_minus_best_single"]["pooled_stratified"] = {
    "diff": float(cindex_stratified(Tall, Eall, Mall, Sall) - cindex_stratified(Tall, Eall, Gall, Sall)),
    "ci": [float(np.percentile(pooled_d, 2.5)), float(np.percentile(pooled_d, 97.5))],
    "p_two_sided": float(min(1, 2 * min((np.array(pooled_d) <= 0).mean(), (np.array(pooled_d) >= 0).mean())))}
# CLL-map: IGHV itself for reference
cm = clin.copy()
A["cllmap_IGHV_alone_C"] = {h: float(cindex(cm.loc[data[h][1].index].time_years.values, cm.loc[data[h][1].index].event.values,
                                            cm.loc[data[h][1].index].U_CLL.fillna(0.5).values)) for h in ("CLLMAP_ICGC", "CLLMAP_DFCI")}
out["A_single_genes"] = A
print("A", json.dumps({h: {k: round(v, 3) for k, v in A["per_cohort"][h].items()} for h in COHORTS}, indent=0))
print("A best", A["best_single_by_mean_C"], json.dumps(A["model4_minus_best_single"], indent=0))

# ================= B: censoring-robust C
Bres = {}
for h in COHORTS:
    T, E, cand = comps[h]
    yy = np.array(list(zip(E.astype(bool), T)), dtype=[("e", bool), ("t", float)])
    r = {"median_followup_y": None, "max_time_y": float(T.max())}
    for tau in (3.0, 5.0):
        n_ev = int(((T <= tau) & (E == 1)).sum())
        if n_ev < 10 or tau >= T.max():
            r[f"tau_{tau:g}"] = {"events_before_tau": n_ev, "skipped": True}; continue
        row = {"events_before_tau": n_ev}
        for k in ("Model4_procedure", "Model4_locked", best):
            uno = concordance_index_ipcw(yy, yy, cand[k], tau=tau)[0]
            Tt, Et = np.minimum(T, tau), np.where(T <= tau, E, 0).astype(bool)
            har = concordance_index_censored(Et, Tt, cand[k])[0]
            row[k] = {"uno": float(uno), "harrell_truncated": float(har)}
        r[f"tau_{tau:g}"] = row
    Bres[h] = r
out["B_censoring_robust_C"] = Bres
print("B", json.dumps({h: {t: ({k: (round(v["uno"], 3), round(v["harrell_truncated"], 3)) for k, v in x.items() if isinstance(v, dict)} if not x.get("skipped") else "skipped")
                           for t, x in r.items() if t.startswith("tau")} for h, r in Bres.items()}))

# ================= C: sex QC
c = cohort()
xs, _ = cllmap.log2tpm_for_genes(c.index, ["XIST", "RPS4Y1", "DDX3Y", "KDM5D"])
ymean = xs[["RPS4Y1", "DDX3Y", "KDM5D"]].mean(axis=1)
pred_male = (ymean > xs["XIST"]).astype(float)
mism = c.index[(pred_male != c.male)]
Cres = {"n": int(len(c)), "recorded_male": int(c.male.sum()), "predicted_male": int(pred_male.sum()),
        "mismatches": int(len(mism)),
        "separation": {"min_Ymean_recorded_male": float(ymean[c.male == 1].min()), "max_Ymean_recorded_female": float(ymean[c.male == 0].max()),
                       "max_XIST_recorded_male": float(xs.XIST[c.male == 1].max()), "min_XIST_recorded_female": float(xs.XIST[c.male == 0].min())}}
sc = pd.concat([score["CLLMAP_ICGC"], score["CLLMAP_DFCI"]]).reindex(c.index)
c["score_z"] = sc.groupby(c.cohort).transform(lambda x: (x - x.mean()) / x.std())


def adj_hr(d):
    d = d[GENOMIC_PANEL + ["score_z", "time_years", "event", "cohort"]].dropna()
    s = CoxPHFitter().fit(d, "time_years", "event", strata=["cohort"]).summary.loc["score_z"]
    return {"n": int(len(d)), "HR": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])], "p": float(s["p"])}


Cres["all_patients"] = {"C": float(cindex_stratified(c.time_years.values, c.event.values, c.score_z.values, c.cohort.values)), **adj_hr(c)}
if len(mism):
    k = c.drop(mism)
    Cres["without_mismatches"] = {"C": float(cindex_stratified(k.time_years.values, k.event.values, k.score_z.values, k.cohort.values)), **adj_hr(k)}
geo_sex = {}
for h in ("GSE39671", "GSE22762"):
    X = raw_geo[h]
    if {"XIST", "RPS4Y1"} <= set(X.columns):
        m = (X["RPS4Y1"] > X["XIST"])
        geo_sex[h] = {"n": int(len(X)), "inferred_male": int(m.sum()), "inferred_male_pct": float(100 * m.mean())}
Cres["geo_inferred_sex"] = geo_sex
out["C_sex_qc"] = Cres
print("C", json.dumps(Cres, indent=0))

# ================= D: duplicate profiles
top = pd.concat([rawvar[h].rank(ascending=False) for h in COHORTS], axis=1).mean(1).sort_values().index[:2000]
D = {}
for h in COHORTS:
    Z = data[h][0][top].values
    R = np.corrcoef(Z); np.fill_diagonal(R, np.nan)
    iu = np.triu_indices_from(R, 1); v = R[iu]
    D[h] = {"n_pairs": int(len(v)), "max_r": float(np.nanmax(v)), "p99_9_r": float(np.nanpercentile(v, 99.9)),
            "pairs_r_gt_0.9": int((v > 0.9).sum())}
Za = data["GSE39671"][0][top].values; Zb = data["GSE22762"][0][top].values
Rab = (Za - Za.mean(1, keepdims=True)) / Za.std(1, keepdims=True) @ ((Zb - Zb.mean(1, keepdims=True)) / Zb.std(1, keepdims=True)).T / Za.shape[1]
D["GSE39671_vs_GSE22762"] = {"n_pairs": int(Rab.size), "max_r": float(Rab.max()), "p99_9_r": float(np.percentile(Rab, 99.9)),
                             "pairs_r_gt_0.9": int((Rab > 0.9).sum()),
                             "each_patient_best_match_r_median": float(np.median(Rab.max(1)))}
out["D_duplicate_profiles"] = D
print("D", json.dumps(D, indent=0))

# ================= E: missing data
E_ = {"n": int(len(c)), "missing_per_covariate": {k: int(c[k].isna().sum()) for k in GENOMIC_PANEL},
      "complete_case_n": int(c[GENOMIC_PANEL].dropna().shape[0]),
      "complete_case_events": int(c.loc[c[GENOMIC_PANEL].dropna().index, "event"].sum())}
out["E_missing_data"] = E_
print("E", E_)

# ================= F: seed stability of step 22 A
EC = pd.get_dummies(c.expression_cluster, prefix="EC").astype(float)
ECC = [k for k in EC.columns if k != "EC_EC-m4"]
c = c.join(EC)
T, Ev, coh = c.time_years.values, c.event.values, c.cohort.values
strata = (c.cohort + "_" + c.event.astype(str)).values
SETS = {"I_EC": ["U_CLL"] + ECC, "I_EC_X": ["U_CLL"] + ECC + ["score_z"],
        "G_EC": GENOMIC_PANEL + ECC, "G_EC_X": GENOMIC_PANEL + ECC + ["score_z"]}
F = []
for s in range(20):
    base = SEED + 1000 * (s + 1)
    oof = {m: np.zeros((10, len(c))) for m in SETS}
    for r in range(10):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=base + r).split(np.zeros(len(c)), strata):
            for m, cols in SETS.items():
                Am = c[cols].values.astype(float)
                a, b = impute_train_median(Am[tr], Am[te]); a, b = standardise(a, b)
                oof[m][r, te] = b @ ridge_cox(a, T[tr], Ev[tr], 0.1)
    cc = {m: float(np.mean([cindex_stratified(T, Ev, oof[m][r], coh) for r in range(10)])) for m in SETS}
    F.append({"seed_base": base, "dC_IGHV_cluster": cc["I_EC_X"] - cc["I_EC"], "dC_full_cluster": cc["G_EC_X"] - cc["G_EC"]})
F = pd.DataFrame(F)
out["F_seed_stability"] = {"n_seed_sets": len(F),
                           **{k: {"mean": float(F[k].mean()), "min": float(F[k].min()), "max": float(F[k].max())}
                              for k in ("dC_IGHV_cluster", "dC_full_cluster")}}
print("F", out["F_seed_stability"])
write_json("23_technical_qc", "technical_qc.json", out)
