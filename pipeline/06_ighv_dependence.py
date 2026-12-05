"""Step 06 — WP3 IGHV dependence (pre-registered, OSF u5fsh). H3: the score is associated with IGHV status but
does not reduce to it. Run Dec 4, 2026. Model 4 (main, post hoc) is added alongside the registered Models 1-2
and labelled as such.

WP3a association: AUC of the locked score for unmutated vs mutated IGHV (bootstrap 95% CI, 2,000 resamples) in
  GSE28654 (U133 Plus 2; 89 patients with unambiguous labels, "MT or UM" excluded) and CLL-map eligible patients
  with IGHV (n 333; cohort-stratified scores). Registered interpretation: AUC < 0.70 weak; 0.70-0.85 partial
  overlap; >= 0.85 the score largely tracks IGHV.
  Not run here (inputs not yet available): GSE51529 (needs GPL6244 annotation), GSE9992 (series matrix).
WP3b added value: CLL-map (ICGC + DFCI), Cox(TTFT ~ IGHV) vs Cox(TTFT ~ IGHV + score), stratified by cohort;
  likelihood-ratio test; change in cohort-stratified C with bootstrap 95% CI (2,000 resamples within cohort).
  Secondary: the same with age added to both models.
WP3c: signature genes that are IGHV surrogates: literature example LPL (registered) plus, empirically, every
  Model 1 gene's AUC for U- vs M-CLL in CLL-map (genes with AUC >= 0.70 or <= 0.30 flagged).
Scoring: locked weights, genes z-scored within cohort (within ICGC and DFCI separately); unmeasured genes = 0.
EXCEPTION: Model 4 was trained on CLL-map, so in CLL-map it is represented by its nested leave-one-cohort-out
held-out score (step 11, --variant composition_free); its locked weights are used only in GSE28654.
"""
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from lifelines import CoxPHFitter
from sklearn.metrics import roc_auc_score
from cllttft.paths import write_json
from cllttft.inputs import require
from cllttft.geo import gene_matrix
from cllttft import cllmap
from cllttft.models import model1, model2, model4, score
from cllttft.metrics import pair_counts

warnings.filterwarnings("ignore")
require("GSE28654_series_matrix.txt.gz", "GPL570.annot.gz", "participants.kpqxtc.tsv", "treatments.byli0k.tsv",
        "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
SEED, B = 20261202, 2000
MODELS = {"model1": model1(), "model2": model2(), "model4_main_posthoc": model4()}  # model4: held-out scores in CLL-map
rng = np.random.default_rng(SEED)


def auc_ci(y, s):
    y, s = np.asarray(y), np.asarray(s)
    a = roc_auc_score(y, s); bs = []
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            bs.append(roc_auc_score(y[i], s[i]))
    return {"auc": float(a), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]}


def verdict(a):
    return "largely tracks IGHV" if a >= 0.85 else "partial overlap" if a >= 0.70 else "weak association"


out = {"WP3a": {}, "WP3b": {}, "WP3c": {}}
# ---- WP3a: GSE28654
Xg, S = gene_matrix("GSE28654_series_matrix.txt.gz", "GPL570.annot.gz")
lab = S["igvh mutation status"].map({"IgVHUM": 1, "IgVHMT": 0})
keep = lab.dropna().index
out["WP3a"]["GSE28654"] = {"n": int(len(keep)), "unmutated": int(lab.loc[keep].sum()), "excluded_ambiguous": int(lab.isna().sum())}
for name, m in MODELS.items():
    s, n = score(Xg.loc[keep], m, mode="within")
    r = auc_ci(lab.loc[keep].values, s.values) | {"genes_measured": n}
    r["verdict"] = verdict(r["auc"]); out["WP3a"]["GSE28654"][name] = r
    print(f"WP3a GSE28654 {name:20s} AUC {r['auc']:.3f} ({r['ci'][0]:.3f}-{r['ci'][1]:.3f}) {r['verdict']}")

# ---- CLL-map scores (within-cohort z)
c = cllmap.cohort()
genes = sorted(set().union(*[set(m.index) for m in MODELS.values()]))
Xc = cllmap.log2tpm_all_genes_sum(c.index)
from cllttft.paths import RESULTS  # noqa: E402
sc = {}
for name, m in MODELS.items():
    if name.startswith("model4"):   # trained on CLL-map -> use held-out scores, z-scored within cohort
        parts = []
        for k in ("ICGC", "DFCI"):
            r = pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_CLLMAP_{k}.csv", index_col=0).risk
            parts.append((r - r.mean()) / r.std())
        sc[name] = pd.concat(parts).loc[c.index]
        continue
    parts = [score(Xc.loc[ids], m, mode="within")[0] for _, ids in c.groupby("cohort").groups.items()]
    sc[name] = pd.concat(parts).loc[c.index]
d = c[["time_years", "event", "cohort", "U_CLL", "age"]].copy()
for name in MODELS:
    d[name] = sc[name]
d = d.dropna(subset=["U_CLL"])
out["WP3a"]["CLLMAP"] = {"n": int(len(d)), "unmutated": int(d.U_CLL.sum())}
for name in MODELS:
    r = auc_ci(d.U_CLL.values, d[name].values); r["verdict"] = verdict(r["auc"]); out["WP3a"]["CLLMAP"][name] = r
    print(f"WP3a CLL-map  {name:20s} AUC {r['auc']:.3f} ({r['ci'][0]:.3f}-{r['ci'][1]:.3f}) {r['verdict']}")

# ---- WP3b: added value beyond IGHV (Cox stratified by cohort; LRT; delta C with bootstrap)
def fit(df, cols):
    return CoxPHFitter().fit(df[cols + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])


def strat_c(df, lp):
    tot = sum(pair_counts(g.time_years.values, g.event.values, lp.loc[g.index].values) for _, g in df.groupby("cohort"))
    return (tot[0] + 0.5 * tot[2]) / tot.sum()


groups = {k: g.index.values for k, g in d.groupby("cohort")}
for adj, base in (("IGHV", ["U_CLL"]), ("IGHV_age", ["U_CLL", "age"])):
    out["WP3b"][adj] = {}
    f0 = fit(d, base); lp0 = pd.Series(f0.predict_log_partial_hazard(d[base]).values.ravel(), index=d.index)
    for name in MODELS:
        dz = d.assign(score=(d[name] - d[name].mean()) / d[name].std())
        f1 = fit(dz, base + ["score"])
        lr = 2 * (f1.log_likelihood_ - f0.log_likelihood_)
        lp1 = pd.Series(f1.predict_log_partial_hazard(dz[base + ["score"]]).values.ravel(), index=d.index)
        c0, c1 = strat_c(d, lp0), strat_c(d, lp1)
        diffs = []
        for _ in range(B):
            idx = np.concatenate([rng.choice(g, len(g), replace=True) for g in groups.values()])
            db = d.loc[idx].reset_index(drop=True)
            l0b, l1b = lp0.loc[idx].reset_index(drop=True), lp1.loc[idx].reset_index(drop=True)
            diffs.append(strat_c(db, l1b) - strat_c(db, l0b))
        out["WP3b"][adj][name] = {"n": int(len(d)), "events": int(d.event.sum()), "LR_chi2": float(lr), "LR_p": float(stats.chi2.sf(lr, 1)),
                                  "HR_per_SD": float(np.exp(f1.params_["score"])), "HR_ci": list(map(float, np.exp(f1.confidence_intervals_.loc["score"]))),
                                  "C_base": float(c0), "C_with_score": float(c1), "delta_C": float(c1 - c0),
                                  "delta_C_ci": [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]}
        r = out["WP3b"][adj][name]
        print(f"WP3b {adj:9s} {name:20s} LR p {r['LR_p']:.1e} HR {r['HR_per_SD']:.2f} dC {r['delta_C']:+.3f} ({r['delta_C_ci'][0]:+.3f} to {r['delta_C_ci'][1]:+.3f})")

# ---- WP3c: Model 1 genes as IGHV surrogates
m1 = MODELS["model1"]
gene_auc = {}
for g in m1.index:
    if g in Xc.columns:
        z = Xc.loc[d.index, g].groupby(d.cohort).transform(lambda v: (v - v.mean()) / v.std())
        if z.notna().all():
            gene_auc[g] = float(roc_auc_score(d.U_CLL.values, z.values))
out["WP3c"] = {"literature_surrogates_in_model1": [g for g in ["LPL"] if g in m1.index],
               "cllmap_gene_auc_unmutated_vs_mutated": dict(sorted(gene_auc.items(), key=lambda kv: -abs(kv[1] - 0.5))),
               "flagged_auc_ge_0.70_or_le_0.30": sorted([g for g, a in gene_auc.items() if a >= 0.70 or a <= 0.30])}
print("WP3c flagged:", out["WP3c"]["flagged_auc_ge_0.70_or_le_0.30"])
write_json("06_ighv_dependence", "ighv_dependence.json", out)
