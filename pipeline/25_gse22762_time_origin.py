"""Step 25 — GSE22762 time origin: internal checks and a stress test of the headline results without it (post hoc,
Dec 6, 2026).

GEO gives GSE22762's outcome as "time to treatment (days)" and "overall survival (days)" without stating the time
origin; the pipeline treats it as time from sampling, like the other cohorts. The original study investigators later
confirmed sample collection as the origin (Dec 2026; treatment status at sampling: step 27). These checks were run
before that confirmation and are kept as an independent consistency check.

A  Internal consistency of the GEO clock (all 151 GSE22762 arrays; no model involved):
   (1) time to treatment never exceeds overall survival (expected if both share one origin);
   (2) maximum and median follow-up by platform. The two platforms were used at different times (U133A/B before
       U133 Plus 2.0) and the series was submitted on one date (Jul 6, 2010). With a sampling origin and one data
       cut-off, follow-up of living patients should be systematically longer for the older-platform samples; with a
       diagnosis origin the platform would not shift follow-up. Mann-Whitney test of OS follow-up in patients alive at
       last contact, U133A vs U133 Plus 2.0;
   (3) the 37 GPL570 patients without time to treatment: mortality compared with the 70 included (patients treated
       before sampling would be expected to be sicker; this is consistent with, not proof of, a sampling origin).
   None of these proves the origin; together they bound how far it could differ from sampling: whatever the origin,
   every patient's interval from origin to last contact is at most max(OS) = 6.1 years (GPL570).
B  Nested leave-one-cohort-out of the Model 4 procedure with GSE22762 removed from training and testing (three
   cohorts; same gene set, configurations and selection rule as step 11; with two training cohorts the inner LOCO
   is train-on-one, test-on-the-other).
C  Locked specification (uni_1000_p1) in plain LOCO over the same three cohorts.
D  Pooled held-out C over GSE39671 + ICGC + DFCI (DerSimonian-Laird, as step 22 D; and cohort-stratified pooled C),
   with and without GSE22762 outcomes in training.
E  CLL-map: held-out score (trained without GSE22762) adjusted for IGHV + genomics + age + sex, and for IGHV +
   expression clusters (Cox, cohort strata).
F  Locked specification refitted on the three cohorts (no GSE22762 outcome anywhere) and scored on the 31 U133A/B
   GSE22762 patients (rule of step 08): C with 5,000-draw bootstrap, compared with locked Model 4 on the same
   patients (paired bootstrap).
The gene set (shared genes and the composition filter) still uses GSE22762 expression, never its outcomes.
"""
import json
import warnings
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, chi2, t as tdist, fisher_exact
from lifelines import CoxPHFitter
from cllttft.paths import RESULTS, step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_variant
from cllttft.loco import MultiCohort, CONFIGS, name
from cllttft.metrics import cindex, cindex_stratified, cindex_lifelines
from cllttft.geo import read_series_matrix, probe_to_gene
from cllttft.models import model4, score
from cllttft.cllmap import GENOMIC_PANEL

warnings.filterwarnings("ignore")
require("GSE22762-GPL570_series_matrix.txt.gz", "GSE22762-GPL96_series_matrix.txt.gz", "GSE22762-GPL97_series_matrix.txt.gz",
        "GPL96.annot.gz", "GPL97.annot.gz", "participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv",
        "cllmap_rnaseq_tpms_full.tsv.gz")
STEP, SEED = "25_gse22762_time_origin", 20261204
OUT = step_dir(STEP)
out = {}

# ================= A: internal consistency of the GEO clock
plat = {}
for p in ("GPL570", "GPL96"):
    _, S = read_series_matrix(f"GSE22762-{p}_series_matrix.txt.gz")
    d = pd.DataFrame({"ttt": pd.to_numeric(S["time to treatment (days)"], errors="coerce"),
                      "os": pd.to_numeric(S["overall survival (days)"], errors="coerce"),
                      "treated": pd.to_numeric(S["treatment status (censoring day)"], errors="coerce"),
                      "dead": pd.to_numeric(S["life status (censoring day)"], errors="coerce")})
    plat[p] = d
A = {}
for p, d in plat.items():
    alive = d[d.dead == 0].os / 365.25
    A[p] = {"n": int(len(d)), "with_ttt": int(d.ttt.notna().sum()), "ttt_gt_os": int((d.ttt > d.os).sum()),
            "os_max_years": float(d.os.max() / 365.25), "os_median_years": float(d.os.median() / 365.25),
            "alive_followup_median_years": float(alive.median()), "alive_followup_min_years": float(alive.min()),
            "deaths": int(d.dead.sum())}
a570, a96 = (plat[p][plat[p].dead == 0].os for p in ("GPL570", "GPL96"))
A["alive_followup_U133A_vs_Plus2_mannwhitney_p"] = float(mannwhitneyu(a96, a570, alternative="two-sided").pvalue)
d = plat["GPL570"]
tab = [[int(d[d.ttt.isna()].dead.sum()), int((d.ttt.isna() & (d.dead == 0)).sum())],
       [int(d[d.ttt.notna()].dead.sum()), int((d.ttt.notna() & (d.dead == 0)).sum())]]
A["GPL570_deaths_without_vs_with_ttt"] = {"without_ttt": f"{tab[0][0]}/{sum(tab[0])}", "with_ttt": f"{tab[1][0]}/{sum(tab[1])}",
                                          "fisher_p": float(fisher_exact(tab)[1])}
A["interpretation"] = ("Consistent with a sampling origin and a common data cut-off; not proof. Confirm from Herold et al. "
                       "2011 Supplementary Methods or the authors.")
out["A_internal_consistency"] = A
print("A", json.dumps(A, indent=1))

# ================= B/C: three-cohort LOCO (no GSE22762)
DATA, clin, GENES, RAWVAR = load_variant("composition_free", include_cllmap=True)
THREE = ["GSE39671", "CLLMAP_ICGC", "CLLMAP_DFCI"]
MC3 = MultiCohort({k: DATA[k] for k in THREE}, {k: RAWVAR[k] for k in THREE})
r11 = json.loads((RESULTS / "11_multicohort_loco_composition_free" / "multicohort_loco.json").read_text())["nested_loco"]
r19 = json.loads((RESULTS / "19_model4_checks" / "model4_checks.json").read_text())["E_locked_specification"]["per_cohort"]
B_, C_, RISK_N, RISK_L = {}, {}, {}, {}
for h in THREE:
    B_[h], RISK_N[h] = MC3.nested(h)
    B_[h]["C_with_GSE22762_in_training"] = r11[h]["C"]
    RISK_N[h].to_csv(OUT / f"heldout_risk_nested_no_gse22762_{h}.csv", float_format="%.10g")
    f = MC3.fit(("uni", 1000, 1.0), [n for n in THREE if n != h])
    RISK_L[h] = pd.Series(f(DATA[h][0].values), index=DATA[h][0].index, name="risk")
    y = DATA[h][1]; T_, E_ = y.time_years.values, y.event.values
    rng = np.random.default_rng(SEED)
    bs = [cindex(T_[i], E_[i], RISK_L[h].values[i]) for i in (rng.integers(0, len(T_), len(T_)) for _ in range(1000))]
    C_[h] = {"C": cindex(T_, E_, RISK_L[h].values), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
             "C_with_GSE22762_in_training": r19[h]["C"]}
    RISK_L[h].to_csv(OUT / f"heldout_risk_locked_spec_no_gse22762_{h}.csv", float_format="%.10g")
    print(f"{h:12s} nested {B_[h]['chosen']:14s} C {B_[h]['C']:.3f} (was {r11[h]['C']:.3f}) | locked spec C {C_[h]['C']:.3f} (was {r19[h]['C']:.3f})")
out["B_nested_procedure_no_gse22762"] = B_
out["C_locked_spec_no_gse22762"] = C_


# ================= D: pooled C over the three cohorts
def dl(est):
    y = np.array([v[0] for v in est.values()]); se = np.array([(v[1][1] - v[1][0]) / 3.92 for v in est.values()])
    w = 1 / se ** 2; fixed = (w * y).sum() / w.sum(); Q = (w * (y - fixed) ** 2).sum(); k = len(y)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (se ** 2 + tau2); mu = (ws * y).sum() / ws.sum(); se_mu = np.sqrt(1 / ws.sum())
    tq = tdist.ppf(0.975, k - 2); pi = [mu - tq * np.sqrt(tau2 + se_mu ** 2), mu + tq * np.sqrt(tau2 + se_mu ** 2)]
    return {"pooled_C": float(mu), "ci": [float(mu - 1.96 * se_mu), float(mu + 1.96 * se_mu)], "tau2": float(tau2),
            "I2_percent": float(max(0.0, (Q - (k - 1)) / Q) * 100) if Q > 0 else 0.0, "prediction_interval_95": [float(pi[0]), float(pi[1])], "k": k}


def strat_pooled(risks):
    T_ = np.concatenate([DATA[h][1].time_years.values for h in THREE]); E_ = np.concatenate([DATA[h][1].event.values for h in THREE])
    R_ = np.concatenate([risks[h].loc[DATA[h][0].index].values for h in THREE]); S_ = np.concatenate([[h] * len(DATA[h][1]) for h in THREE])
    return float(cindex_stratified(T_, E_, R_, S_))


old_n = {h: pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_{h}.csv", index_col=0).risk for h in THREE}
old_l = {h: pd.read_csv(RESULTS / "19_model4_checks" / f"heldout_risk_locked_spec_{h}.csv", index_col=0).risk for h in THREE}
out["D_pooled_three_cohorts"] = {
    "nested_no_gse22762": {**dl({h: (B_[h]["C"], B_[h]["ci"]) for h in THREE}), "stratified_pooled_C": strat_pooled(RISK_N)},
    "nested_with_gse22762_in_training": {**dl({h: (r11[h]["C"], r11[h]["ci"]) for h in THREE}), "stratified_pooled_C": strat_pooled(old_n)},
    "locked_spec_no_gse22762": {**dl({h: (C_[h]["C"], C_[h]["ci"]) for h in THREE}), "stratified_pooled_C": strat_pooled(RISK_L)},
    "locked_spec_with_gse22762_in_training": {**dl({h: (r19[h]["C"], r19[h]["ci"]) for h in THREE}), "stratified_pooled_C": strat_pooled(old_l)},
    "four_cohort_reference_step22": json.loads((RESULTS / "22_marker_adjustment" / "marker_adjustment.json").read_text())["D_random_effects"]}
print("D", {k: (round(v["pooled_C"], 3), round(v["stratified_pooled_C"], 3)) for k, v in out["D_pooled_three_cohorts"].items() if "pooled_C" in v})

# ================= E: CLL-map adjusted HRs for scores trained without GSE22762
c = clin.copy()
EC = pd.get_dummies(c.expression_cluster, prefix="EC").astype(float)
EC_COLS = [k for k in EC.columns if k != "EC_EC-m4"]
c = c.join(EC)
Eres = {}
for lab, rk in (("nested", RISK_N), ("locked_spec", RISK_L)):
    c["s"] = pd.concat([rk["CLLMAP_ICGC"], rk["CLLMAP_DFCI"]]).reindex(c.index)
    c["z"] = c.groupby("cohort").s.transform(lambda v: (v - v.mean()) / v.std())
    Eres[lab] = {}
    for cov_name, cov in (("IGHV_genomics_age_sex", GENOMIC_PANEL), ("IGHV_clusters", ["U_CLL"] + EC_COLS)):
        d = c[cov + ["z", "time_years", "event", "cohort"]].dropna()
        s = CoxPHFitter().fit(d, "time_years", "event", strata=["cohort"]).summary.loc["z"]
        Eres[lab][cov_name] = {"n": int(len(d)), "HR_per_SD": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])],
                               "p": float(s["p"])}
out["E_cllmap_adjusted_no_gse22762"] = Eres
print("E", {k: {kk: round(vv["HR_per_SD"][0], 2) for kk, vv in v.items()} for k, v in Eres.items()})

# ================= F: three-cohort locked specification on the 31 U133A/B patients
f3 = MC3.fit(("uni", 1000, 1.0), THREE)
w3 = f3(np.eye(len(GENES))) - f3(np.zeros((1, len(GENES))))[0]
W3 = pd.DataFrame({"weight": w3}, index=GENES); W3 = W3[W3.weight != 0]
W3.rename_axis("gene").sort_values("weight", key=np.abs, ascending=False).to_csv(OUT / "weights_locked_spec_no_gse22762.csv", float_format="%.10g")
M4 = model4()
XA, SA = read_series_matrix("GSE22762-GPL96_series_matrix.txt.gz")
XB, SB = read_series_matrix("GSE22762-GPL97_series_matrix.txt.gz")
pidA, pidB = SA.title.str.extract(r"(GED\d+)")[0], SB.title.str.extract(r"(GED\d+)")[0]
XA.columns, XB.columns = pidA.loc[XA.columns].values, pidB.loc[XB.columns].values
parts = []
for Xp, ann in ((XA, "GPL96.annot.gz"), (XB, "GPL97.annot.gz")):
    m = probe_to_gene(ann, all_symbols=True); m = m[m.index.isin(Xp.index)]
    parts.append(Xp.loc[m.index, pidA.values].set_axis(m.values, axis=0))
X = pd.concat(parts).groupby(level=0).median().T
S = SA.set_index(pd.Series(pidA.values, index=SA.index).loc[SA.index].values)
keep = S.index[S["time to treatment (days)"].ne("NA") & S["treatment status (censoring day)"].isin(["0", "1"])]
X, S = X.loc[keep], S.loc[keep]
T = S["time to treatment (days)"].astype(float).values / 365.25; Ev = S["treatment status (censoring day)"].astype(int).values
assert len(T) == 31 and Ev.sum() == 21
s3, n3 = score(X, W3); s4, n4 = score(X, M4)
rng = np.random.default_rng(20261202); idx = [rng.integers(0, len(T), len(T)) for _ in range(5000)]
b3 = np.array([cindex_lifelines(T[i], Ev[i], s3.values[i]) for i in idx]); b4 = np.array([cindex_lifelines(T[i], Ev[i], s4.values[i]) for i in idx])
out["F_u133ab_no_gse22762_outcomes"] = {
    "n": 31, "events": 21, "genes_measured": int(n3), "genes_in_model": int(len(W3)),
    "C_three_cohort_spec": cindex_lifelines(T, Ev, s3.values), "ci": [float(np.percentile(b3, 2.5)), float(np.percentile(b3, 97.5))],
    "C_model4_locked": cindex_lifelines(T, Ev, s4.values), "ci_model4": [float(np.percentile(b4, 2.5)), float(np.percentile(b4, 97.5))],
    "diff_three_minus_model4": [float(cindex_lifelines(T, Ev, s3.values) - cindex_lifelines(T, Ev, s4.values)), float(np.percentile(b3 - b4, 2.5)), float(np.percentile(b3 - b4, 97.5))],
    "weight_correlation_with_model4_shared_genes": float(W3.join(M4, rsuffix="_m4", how="inner").corr().iloc[0, 1]),
    "gene_overlap_with_model4": int(len(set(W3.index) & set(M4.index)))}
print("F", json.dumps(out["F_u133ab_no_gse22762_outcomes"], indent=1))
write_json(STEP, "gse22762_time_origin.json", out)
