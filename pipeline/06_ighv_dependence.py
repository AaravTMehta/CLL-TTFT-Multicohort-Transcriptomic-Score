"""Step 06 — WP3 IGHV dependence (pre-registered, OSF u5fsh). H3: the score is associated with IGHV status but
does not reduce to it. Run Dec 4, 2026. Model 4 (main, post hoc) is added alongside the registered Models 1-2
and labelled as such.

WP3a association: AUC of the locked score for unmutated vs mutated IGHV (bootstrap 95% CI, 2,000 resamples) in
  GSE28654 (U133 Plus 2; 89 patients with unambiguous labels, "MT or UM" excluded) and CLL-map eligible patients
  with IGHV (n 333; cohort-stratified scores). Registered interpretation: AUC < 0.70 weak; 0.70-0.85 partial
  overlap; >= 0.85 the score largely tracks IGHV.
  plus GSE51529 (HuGene 1.0 ST; CLL samples only) and GSE9992 (U133A; first array per patient), as registered.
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
require("GSE28654_series_matrix.txt.gz", "GPL570.annot.gz", "GSE51529-GPL6244_series_matrix.txt.gz", "GPL6244.annot.gz",
        "GSE9992_series_matrix.txt.gz", "GPL96.annot.gz", "participants.kpqxtc.tsv", "treatments.byli0k.tsv",
        "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
SEED, B = 20261202, 2000
MODELS = {"model1": model1(), "model2": model2(), "model4_main_posthoc": model4()}  # model4: held-out scores in CLL-map
def rng_for(*keys):
    """Independent, named random stream per analysis (seed + CRC32 of the keys), so adding or removing a cohort
    or model never changes the bootstrap of any other analysis."""
    import zlib
    return np.random.default_rng([SEED] + [zlib.crc32(k.encode()) for k in keys])


def auc_ci(y, s, rng):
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
# ---- WP3a: GEO cohorts with IGHV labels (CLL-enriched samples; no time to treatment)
def geo_labels():
    Xg, S = gene_matrix("GSE28654_series_matrix.txt.gz", "GPL570.annot.gz")
    yield "GSE28654", Xg, S["igvh mutation status"].map({"IgVHUM": 1, "IgVHMT": 0}), None
    Xg, S = gene_matrix("GSE51529-GPL6244_series_matrix.txt.gz", "GPL6244.annot.gz")
    cll = S.source_name_ch1.str.startswith("Human chronic lymphocytic leukemia")
    lab = S["igvh mutational status (fais et al. j clin invest, 1998)"].map({"unmut": 1, "mut": 0}).where(cll)
    yield "GSE51529", Xg, lab, "CLL samples only (tonsil B-cell controls excluded); 'nd'/NA excluded"
    Xg, S = gene_matrix("GSE9992_series_matrix.txt.gz", "GPL96.annot.gz")
    pid, rep = S.title.str.split("_").str[0], S.title.str.split("_").str[-1]
    first = ~pid.duplicated(keep="first")
    lab = S["sex"].str.extract(r"VH status: (\w+)")[0].map({"unmut": 1, "mut": 0}).where(first)
    yield "GSE9992", Xg, lab, ("GEO lists 60 distinct patient codes, so all 60 arrays are used (the WP0 note of 51 patients / 60 arrays "
                               "could not be confirmed from GEO; deviation from the registered 'first array per patient'); possible "
                               "patient overlap with GSE51529 (same group) not checkable")


for coh, Xg, lab, note in geo_labels():
    keep = lab.dropna().index
    out["WP3a"][coh] = {"n": int(len(keep)), "unmutated": int(lab.loc[keep].sum()), "excluded": int(lab.isna().sum()), "note": note}
    for name, m in MODELS.items():
        s_, n = score(Xg.loc[keep], m, mode="within")
        r = auc_ci(lab.loc[keep].values, s_.values, rng_for("WP3a", coh, name)) | {"genes_measured": n}
        r["verdict"] = verdict(r["auc"]); out["WP3a"][coh][name] = r
        print(f"WP3a {coh:9s} {name:20s} AUC {r['auc']:.3f} ({r['ci'][0]:.3f}-{r['ci'][1]:.3f}) genes {n} {r['verdict']}")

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
    r = auc_ci(d.U_CLL.values, d[name].values, rng_for("WP3a", "CLLMAP", name)); r["verdict"] = verdict(r["auc"]); out["WP3a"]["CLLMAP"][name] = r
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
        rng = rng_for("WP3b", adj, name)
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
