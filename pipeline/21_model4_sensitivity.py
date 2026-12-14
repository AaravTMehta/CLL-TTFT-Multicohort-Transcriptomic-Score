"""Step 21 — Model 4 sensitivity: training-only filter, single-patient scoring, partial CLL-IPI (post hoc, Dec 4, 2026).

A  Training-only composition filter. Step 15 chooses the composition-linked genes from the expression of all four
   cohorts (no outcomes), so the held-out cohort's expression helps decide which genes are removed (transductive
   preprocessing). Here the same rule (|r| >= 0.4 with a platelet / myeloid / erythroid / T-NK score, averaged over
   cohorts, plus the non-tumour marker genes) is applied inside every leave-one-cohort-out fold using the three
   training cohorts only. The held-out cohort's expression then enters nothing except its own within-cohort
   z-scoring and the shared-gene list. Reported: nested-procedure C and locked-specification (uni_1000_p1) C.
B  Single-patient scoring with a fixed reference. The model normally z-scores genes within the batch being scored.
   Here each held-out patient is standardised with the mean and SD of a different, same-platform training cohort
   (CLL-map DFCI <-> ICGC; GSE22762 <-> GSE39671), so every patient is scored on its own, without its batch.
   Locked-specification model fitted without the held-out cohort. Reported: C, and the mean score shift relative to
   within-batch scoring (calibration-in-the-large).
C  Partial CLL-IPI. Stage and beta2-microglobulin are not recorded in the public CLL-map data, so the full CLL-IPI
   and IPS-E cannot be computed. The available CLL-IPI factors are scored with their published points (TP53
   aberration 4, unmutated IGHV 2, age > 65 years 1). Cox model with cohort strata: held-out Model 4 score
   (locked specification, step 19 E) adjusted for the partial CLL-IPI; likelihood-ratio test of the score.
"""
import json
import warnings
import numpy as np
import pandas as pd
from scipy.stats import chi2
from lifelines import CoxPHFitter
from cllttft.paths import RESULTS, step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_all, COHORTS
from cllttft.loco import MultiCohort
from cllttft.microarray import load_cohort
from cllttft.metrics import cindex, cindex_stratified
from cllttft import cllmap

warnings.filterwarnings("ignore")
require("gse39671_X_gene_aligned.tsv.gz", "gse22762_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv",
        "gse22762_survival_aligned.csv", "participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv",
        "cllmap_rnaseq_tpms_full.tsv.gz")
SEED, R_CUT = 20261204, 0.4
OUT = step_dir("21_model4_sensitivity")
S15 = RESULTS / "15_cell_composition"
NONTUMOUR = ["platelet", "myeloid", "erythroid", "T_NK"]
out = {}

DATA, clin, GENES, RAWVAR = load_all(include_cllmap=True)
c15 = json.loads((S15 / "cell_composition.json").read_text())
nontumour_markers = {g for k in NONTUMOUR for g in c15["markers"][k]} & set(GENES)
global_drop = set(pd.read_csv(S15 / "genes_dropped.csv").gene)


def gene_r(h):
    """Within-cohort Pearson r of every gene with each non-tumour composition score (expression only)."""
    Z = DATA[h][0]
    C = pd.read_csv(S15 / f"composition_scores_{h}.csv", index_col=0).loc[Z.index, NONTUMOUR]
    Cz = (C - C.mean()) / C.std(ddof=0)
    return pd.DataFrame({k: (Z.values * Cz[k].values[:, None]).mean(0) for k in NONTUMOUR}, index=GENES)


R = {h: gene_r(h) for h in COHORTS}


def boot_ci(T, E, risk, n=1000):
    rng = np.random.default_rng(SEED)
    bs = [cindex(T[i], E[i], risk[i]) for i in (rng.integers(0, len(T), len(T)) for _ in range(n))]
    return [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]


# ================= A: training-only composition filter
ref11 = json.loads((RESULTS / "11_multicohort_loco_composition_free" / "multicohort_loco.json").read_text())
ref19 = json.loads((RESULTS / "19_model4_checks" / "model4_checks.json").read_text())["E_locked_specification"]["per_cohort"]
A = {}
for h in COHORTS:
    train = [n for n in COHORTS if n != h]
    r_avg = sum(R[n] for n in train) / len(train)
    drop = set(r_avg.index[(r_avg.abs() >= R_CUT).any(axis=1)]) | nontumour_markers
    keep = [g for g in GENES if g not in drop]
    MC = MultiCohort({n: (DATA[n][0][keep], DATA[n][1]) for n in COHORTS}, {n: RAWVAR[n][keep] for n in COHORTS})
    nest, _ = MC.nested(h)
    risk = MC.fit(("uni", 1000, 1.0), train)(DATA[h][0][keep].values)
    y = DATA[h][1]; T, E = y.time_years.values, y.event.values
    A[h] = {"n_genes_dropped": len(drop), "overlap_with_global_filter": len(drop & global_drop),
            "procedure": {"chosen": nest["chosen"], "C": nest["C"], "ci": nest["ci"],
                          "C_global_filter_step11": ref11["nested_loco"][h]["C"]},
            "locked_spec": {"C": cindex(T, E, risk), "ci": boot_ci(T, E, risk), "C_global_filter_step19": ref19[h]["C"]}}
    print(f"A {h:12s} dropped {len(drop)} (overlap {len(drop & global_drop)}/{len(global_drop)}): procedure "
          f"{nest['C']:.3f} (global {ref11['nested_loco'][h]['C']:.3f}); locked spec {A[h]['locked_spec']['C']:.3f} (global {ref19[h]['C']:.3f})")
A["mean_C_procedure"] = float(np.mean([A[h]["procedure"]["C"] for h in COHORTS]))
A["mean_C_locked_spec"] = float(np.mean([A[h]["locked_spec"]["C"] for h in COHORTS]))
out["A_training_only_composition_filter"] = A

# ================= B: single-patient scoring with a fixed same-platform reference
keep = [g for g in GENES if g not in global_drop]
MV = MultiCohort({n: (DATA[n][0][keep], DATA[n][1]) for n in COHORTS}, {n: RAWVAR[n][keep] for n in COHORTS})
raw = {}
for nm in ("gse39671", "gse22762"):
    raw[nm.upper()] = load_cohort(nm)[0]
Xc = cllmap.log2tpm_multicohort(clin.index)
for k in ("ICGC", "DFCI"):
    raw[f"CLLMAP_{k}"] = Xc.loc[clin.index[clin.cohort == k]]
raw = {h: raw[h].loc[DATA[h][0].index, keep] for h in COHORTS}
REF = {"CLLMAP_DFCI": "CLLMAP_ICGC", "CLLMAP_ICGC": "CLLMAP_DFCI", "GSE22762": "GSE39671", "GSE39671": "GSE22762"}
B = {}
for h, ref in REF.items():
    f = MV.fit(("uni", 1000, 1.0), [n for n in COHORTS if n != h])
    own = f(DATA[h][0][keep].values)
    mu, sd = raw[ref].mean(), raw[ref].std(ddof=0).replace(0, np.nan)
    Zr = ((raw[h] - mu) / sd).fillna(0.0)
    single = f(Zr.values)
    y = DATA[h][1]; T, E = y.time_years.values, y.event.values
    B[h] = {"reference_cohort": ref, "C_within_batch": cindex(T, E, own), "C_fixed_reference": cindex(T, E, single),
            "ci_fixed_reference": boot_ci(T, E, single), "spearman_scores": float(pd.Series(own).corr(pd.Series(single), method="spearman")),
            "mean_shift_in_SD_of_within_batch_score": float((single.mean() - own.mean()) / own.std())}
    print(f"B {h:12s} ref {ref:12s} C within-batch {B[h]['C_within_batch']:.3f} -> fixed reference {B[h]['C_fixed_reference']:.3f}; "
          f"rho {B[h]['spearman_scores']:.3f}; shift {B[h]['mean_shift_in_SD_of_within_batch_score']:+.2f} SD")
out["B_single_patient_fixed_reference"] = B

# ================= C: partial CLL-IPI (TP53 4, IGHV 2, age > 65 1; stage and beta2M unavailable)
c = clin.copy()
lk = pd.concat([pd.read_csv(RESULTS / "19_model4_checks" / f"heldout_risk_locked_spec_CLLMAP_{k}.csv", index_col=0).risk for k in ("ICGC", "DFCI")])
c["score"] = lk.reindex(c.index)
c["score_z"] = c.groupby("cohort").score.transform(lambda s: (s - s.mean()) / s.std())
c["pIPI"] = 4 * c.TP53_any + 2 * c.U_CLL + 1 * (c.age > 65)
d = c[["score_z", "pIPI", "time_years", "event", "cohort"]].dropna()
fit = lambda cols: CoxPHFitter().fit(d[cols + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])
f_ipi, f_both = fit(["pIPI"]), fit(["pIPI", "score_z"])
lr = 2 * (f_both.log_likelihood_ - f_ipi.log_likelihood_)
sm = f_both.summary.loc["score_z"]
out["C_partial_CLL_IPI"] = {
    "n": int(len(d)), "events": int(d.event.sum()), "points": "TP53 aberration 4, unmutated IGHV 2, age > 65 y 1",
    "unavailable": "clinical stage (Binet/Rai), beta2-microglobulin; IPS-E also needs lymphocyte count and palpable nodes",
    "C_partial_IPI_stratified": float(cindex_stratified(d.time_years, d.event, d.pIPI, d.cohort)),
    "C_score_stratified": float(cindex_stratified(d.time_years, d.event, d.score_z, d.cohort)),
    "HR_score_adj_partial_IPI": [float(sm["exp(coef)"]), float(sm["exp(coef) lower 95%"]), float(sm["exp(coef) upper 95%"])],
    "p_score_adj": float(sm["p"]), "LR_score_given_partial_IPI": {"chi2": float(lr), "df": 1, "p": float(chi2.sf(lr, 1))},
    "risk_groups_n": {k: int(v) for k, v in pd.cut(d.pIPI, [-1, 1, 3, 6, 10], labels=["low", "intermediate", "high", "very_high"]).value_counts().sort_index().items()}}
print("C partial CLL-IPI:", {k: v for k, v in out["C_partial_CLL_IPI"].items() if k.startswith(("C_", "HR", "p_"))})
write_json("21_model4_sensitivity", "model4_sensitivity.json", out)
