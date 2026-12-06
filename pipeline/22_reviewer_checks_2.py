"""Step 22 — Second round of reviewer checks on Model 4 (post hoc, Dec 5, 2026).

Uses the held-out Model 4 scores already written by step 11 (procedure, composition-filtered) and step 19 E (locked
specification). Nothing is refitted on expression; only small clinical Cox models are fitted.

A  Beyond the published CLL-map expression clusters (Knisbacher 2022; 8 clusters, unsupervised, outcome-free).
   (1) Cox with cohort strata: held-out score adjusted for IGHV + expression cluster, and for IGHV + 12 genomic
       lesions/mutations + age + sex + expression cluster; likelihood-ratio test of the score.
   (2) Discrimination: IGHV + cluster vs IGHV + cluster + score, each a ridge Cox (penalty 0.1, as step 10) fitted
       by 10 x 5-fold CV stratified by cohort x event; pooled cohort-stratified out-of-fold C; 95% CI of the
       difference by resampling patients within cohort (2,000 draws, as step 16).
       EXPLORATORY (external referee, Dec 5, 2026): the held-out scores were generated before these splits, and an
       ICGC patient's score came from a model trained with DFCI outcomes (and vice versa), so test-fold outcomes can
       inform training-fold scores. The fully nested replacement is step 24.
   (3) Mean score by cluster.
B  Beyond epigenetics: epitype (n-/i-/m-CLL) and epiCMIT (methylation clock), n with both = 298 minus unclassified.
   Cox with cohort strata, score adjusted for IGHV + genomics + age + sex + epitype + epiCMIT (+ expression cluster
   + IGLV3-21 R110 in a "everything public" model).
C  Competing risk of death without treatment (CLL-map records vital status).
   (1) Cause-specific Cox of death without prior treatment on the score (does the score predict dying untreated?);
       adjusted for IGHV + age + sex only (27 deaths are too few for the full genomic panel).
   (2) Fine-Gray subdistribution HR for first treatment, death untreated as competing event (Geskus weighting,
       censoring distribution by Kaplan-Meier within cohort; weighted Cox with delayed entry, robust SE, cohort strata),
       unadjusted and adjusted for IGHV + genomics + age + sex.
   (3) Composite endpoint: first treatment or death, whichever first; adjusted HR.
   (4) Aalen-Johansen cumulative incidence of treatment at 5 years by held-out score tertile (within cohort).
D  Between-cohort heterogeneity: DerSimonian-Laird random-effects pooling of the four held-out C-indices (procedure
   and locked specification), SE from the bootstrap 95% CI width / 3.92; tau^2, I^2, 95% prediction interval.
E  Patient overlap inside GSE22762: patient codes (GEDnnn) in the sample titles of the GPL570 and GPL96/GPL97 series.
"""
import gzip
import json
import re
import warnings
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm, t as tdist
from sklearn.model_selection import StratifiedKFold
from lifelines import CoxPHFitter, KaplanMeierFitter, AalenJohansenFitter
from cllttft.paths import RESULTS, DATA, write_json
from cllttft.inputs import require
from cllttft.cllmap import cohort, GENOMIC_PANEL
from cllttft.metrics import cindex_stratified
from cllttft.validation import ridge_cox, standardise, impute_train_median

warnings.filterwarnings("ignore")
require("participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv",
        "GSE22762-GPL570_series_matrix.txt.gz", "GSE22762-GPL96_series_matrix.txt.gz", "GSE22762-GPL97_series_matrix.txt.gz")
SEED, B = 20261204, 2000
out = {}

c = cohort()
proc = pd.concat([pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_CLLMAP_{k}.csv",
                              index_col=0).risk for k in ("ICGC", "DFCI")])
lock = pd.concat([pd.read_csv(RESULTS / "19_model4_checks" / f"heldout_risk_locked_spec_CLLMAP_{k}.csv",
                              index_col=0).risk for k in ("ICGC", "DFCI")])
for nm, s in (("score_z", proc), ("lock_z", lock)):
    c[nm] = s.reindex(c.index)
    c[nm] = c.groupby("cohort")[nm].transform(lambda x: (x - x.mean()) / x.std())

EC = pd.get_dummies(c.expression_cluster, prefix="EC").astype(float)
EC_REF = "EC_EC-m4"                      # largest M-CLL cluster as reference
EC_COLS = [k for k in EC.columns if k != EC_REF]
EPI = pd.get_dummies(c.cll_epitype.where(c.cll_epitype.isin(["n-CLL", "i-CLL", "m-CLL"])), prefix="EPI").astype(float)
EPI[c.cll_epitype.isin(["n-CLL", "i-CLL", "m-CLL"]) == False] = np.nan  # noqa: E712
EPI_COLS = ["EPI_n-CLL", "EPI_i-CLL"]   # m-CLL reference
c = c.join(EC).join(EPI)
c["IGLV3_21_R110"] = (c["IGLV3-21_R110"] == "Yes").astype(float)
c["epiCMIT"] = c.epicmit.astype(float)
GEN = GENOMIC_PANEL                     # IGHV + 12 lesions/mutations + age + sex


def cox(d, cols, dur="time_years", ev="event", **kw):
    return CoxPHFitter(**kw).fit(d[cols + [dur, ev, "cohort"]], dur, ev, strata=["cohort"])


def score_test(cols, score="score_z", extra_rows=None):
    d = c[cols + [score, "time_years", "event", "cohort"]].dropna()
    f0, f1 = cox(d, cols), cox(d, cols + [score])
    lr = 2 * (f1.log_likelihood_ - f0.log_likelihood_)
    s = f1.summary.loc[score]
    res = {"n": int(len(d)), "events": int(d.event.sum()), "covariates": cols,
           "HR_per_SD": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])],
           "p": float(s["p"]), "LR_chi2": float(lr), "LR_p": float(chi2.sf(lr, 1))}
    if extra_rows:
        res["other_HR"] = {r: [float(f1.summary.loc[r, "exp(coef)"]), float(f1.summary.loc[r, "p"])] for r in extra_rows if r in f1.summary.index}
    return res


# ================= A: published expression clusters
A = {"cluster_counts": {k: int(v) for k, v in c.expression_cluster.value_counts().items()},
     "reference_cluster": EC_REF}
for sc in ("score_z", "lock_z"):
    A[sc] = {"IGHV_plus_cluster": score_test(["U_CLL"] + EC_COLS, sc),
             "IGHV_genomics_age_sex_plus_cluster": score_test(GEN + EC_COLS, sc)}
# LR of clusters given IGHV + genomics + score (do clusters still add?)
d = c[GEN + EC_COLS + ["score_z", "time_years", "event", "cohort"]].dropna()
f0, f1 = cox(d, GEN + ["score_z"]), cox(d, GEN + ["score_z"] + EC_COLS)
lr = 2 * (f1.log_likelihood_ - f0.log_likelihood_)
A["LR_clusters_given_genomics_and_score"] = {"chi2": float(lr), "df": len(EC_COLS), "p": float(chi2.sf(lr, len(EC_COLS)))}
A["mean_score_by_cluster"] = {k: float(v) for k, v in c.groupby("expression_cluster").score_z.mean().sort_values().items()}

# (2) CV discrimination: IGHV + cluster vs IGHV + cluster + score (procedure score)
T, E, coh = c.time_years.values, c.event.values, c.cohort.values
strata = (c.cohort + "_" + c.event.astype(str)).values
SETS = {"I_EC": ["U_CLL"] + EC_COLS, "I_EC_X": ["U_CLL"] + EC_COLS + ["score_z"],
        "G_EC": GEN + EC_COLS, "G_EC_X": GEN + EC_COLS + ["score_z"], "X": ["score_z"]}
OOF = {m: np.zeros((10, len(c))) for m in SETS}
for r in range(10):
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=SEED + r).split(np.zeros(len(c)), strata):
        for m, cols in SETS.items():
            Am = c[cols].values.astype(float)
            a, b = impute_train_median(Am[tr], Am[te]); a, b = standardise(a, b)
            risk = b @ ridge_cox(a, T[tr], E[tr], 0.1)
            OOF[m][r, te] = (risk - risk.mean()) / (risk.std() + 1e-12)


def cstrat(m, idx):
    return float(np.mean([cindex_stratified(T[idx], E[idx], OOF[m][r, idx], coh[idx]) for r in range(10)]))


allidx = np.arange(len(c))
A["cv_C"] = {m: cstrat(m, allidx) for m in SETS}
rng = np.random.default_rng(SEED)
groups = [np.where(coh == k)[0] for k in np.unique(coh)]
PAIRS = [("I_EC_X", "I_EC"), ("G_EC_X", "G_EC"), ("X", "I_EC"), ("X", "G_EC")]
diffs = {p: [] for p in PAIRS}
for _ in range(B):
    idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
    cc = {m: cstrat(m, idx) for m in {x for p in PAIRS for x in p}}
    for p in PAIRS:
        diffs[p].append(cc[p[0]] - cc[p[1]])
A["cv_differences"] = {f"{a}-{b}": {"dC": A["cv_C"][a] - A["cv_C"][b],
                                    "ci": [float(np.percentile(diffs[(a, b)], 2.5)), float(np.percentile(diffs[(a, b)], 97.5))]}
                       for a, b in PAIRS}
out["A_expression_clusters"] = A
print("A", json.dumps({k: A[k] for k in ("cv_C", "cv_differences", "LR_clusters_given_genomics_and_score")}, indent=1))
print("A HR", {sc: {k: (round(v["HR_per_SD"][0], 2), v["LR_p"]) for k, v in A[sc].items()} for sc in ("score_z", "lock_z")})

# ================= B: epigenetics (+ everything public)
Bres = {}
for sc in ("score_z", "lock_z"):
    Bres[sc] = {"IGHV_genomics_age_sex_epitype_epiCMIT": score_test(GEN + EPI_COLS + ["epiCMIT"], sc, EPI_COLS + ["epiCMIT", "U_CLL"]),
                "everything_public": score_test(GEN + EPI_COLS + ["epiCMIT"] + EC_COLS + ["IGLV3_21_R110"], sc,
                                                EPI_COLS + ["epiCMIT", "U_CLL", "IGLV3_21_R110"])}
out["B_epigenetics"] = Bres
print("B", {sc: {k: (round(v["n"]), round(v["HR_per_SD"][0], 2), [round(x, 2) for x in v["HR_per_SD"][1:]], v["LR_p"]) for k, v in Bres[sc].items()} for sc in Bres})

# ================= C: competing risk of death without treatment
c["dead"] = (c.vital_status == "dead").astype(int)
c["status"] = np.where(c.event == 1, 1, np.where(c.dead == 1, 2, 0))   # 1 treatment, 2 death untreated, 0 censored
C = {"n": int(len(c)), "treated": int((c.status == 1).sum()), "died_untreated": int((c.status == 2).sum()),
     "censored_alive": int((c.status == 0).sum())}
# check: for status 2, time_years is the death time
dd = c[c.status == 2]
C["death_time_check_max_abs_diff_days"] = float((dd.time_years * 365.25 - dd.death_days_from_samp).abs().max())
# (1) cause-specific Cox: death untreated
c["ev_death"] = (c.status == 2).astype(int)
for nm, cols in (("unadjusted", []), ("adj_IGHV_age_sex", ["U_CLL", "age", "male"])):   # 27 deaths: too few for the full panel
    d = c[cols + ["score_z", "time_years", "ev_death", "cohort"]].dropna()
    s = cox(d, cols + ["score_z"], ev="ev_death").summary.loc["score_z"]
    C[f"cause_specific_death_untreated_{nm}"] = {"HR": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])], "p": float(s["p"])}


# (2) Fine-Gray via Geskus weights
def fine_gray_data(df):
    rows = []
    for k, g in df.groupby("cohort"):
        km = KaplanMeierFitter().fit(g.time_years, (g.status == 0).astype(int))   # censoring distribution
        G = lambda t: float(km.survival_function_at_times(t).iloc[0])  # noqa: E731
        ev_times = np.sort(g.loc[g.status == 1, "time_years"].unique())
        tmax = g.time_years.max()
        for pid, r in g.iterrows():
            base = dict(r); base["pid"] = pid
            if r.status in (0, 1):
                rows.append({**base, "start": 0.0, "stop": r.time_years, "fg_event": int(r.status == 1), "w": 1.0})
            else:   # competing event: stays in risk set with decreasing weight
                s = r.time_years; Gs = G(s - 1e-9)
                rows.append({**base, "start": 0.0, "stop": s, "fg_event": 0, "w": 1.0})
                cuts = [s] + [t for t in ev_times if t > s] + ([tmax + 1e-6] if tmax + 1e-6 > s else [])
                for a, b in zip(cuts[:-1], cuts[1:]):
                    w = G(b - 1e-9) / Gs if Gs > 0 else 0.0
                    if w > 0 and b > a:
                        rows.append({**base, "start": a, "stop": b, "fg_event": 0, "w": w})
    fg = pd.DataFrame(rows)
    return fg[fg.stop > fg.start]   # 3 patients censored at day 0 contribute no time at risk


for nm, cols in (("unadjusted", []), ("adj_IGHV_genomics_age_sex", GEN)):
    d = c[cols + ["score_z", "time_years", "status", "cohort"]].dropna()
    fg = fine_gray_data(d)
    f = CoxPHFitter().fit(fg[cols + ["score_z", "start", "stop", "fg_event", "w", "pid", "cohort"]], "stop", "fg_event",
                          entry_col="start", weights_col="w", cluster_col="pid", robust=True, strata=["cohort"])
    s = f.summary.loc["score_z"]
    C[f"fine_gray_treatment_{nm}"] = {"n": int(len(d)), "sHR": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])], "p": float(s["p"])}
    # same weighted machinery with no competing deaths reproduces the ordinary Cox? (sanity: cause-specific)
# (3) composite: treatment or death
c["ev_comp"] = (c.status > 0).astype(int)
for sc in ("score_z", "lock_z"):
    d = c[GEN + [sc, "time_years", "ev_comp", "cohort"]].dropna()
    s = cox(d, GEN + [sc], ev="ev_comp").summary.loc[sc]
    C[f"composite_treatment_or_death_adj_{sc}"] = {"n": int(len(d)), "events": int(d.ev_comp.sum()),
                                                   "HR": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])], "p": float(s["p"])}
# (4) cumulative incidence at 5 y by tertile (within cohort)
c["tert"] = c.groupby("cohort").score_z.transform(lambda x: pd.qcut(x, 3, labels=False))
cif = {}
for tq, g in c.groupby("tert"):
    aj = AalenJohansenFitter(seed=SEED).fit(g.time_years, g.status, event_of_interest=1)
    km = KaplanMeierFitter().fit(g.time_years, g.event)
    cif[["low", "mid", "high"][int(tq)]] = {"n": int(len(g)), "CIF_treatment_5y_AJ": float(aj.predict(5.0)),
                                             "one_minus_KM_5y": float(1 - km.survival_function_at_times(5.0).iloc[0]),
                                             "died_untreated": int((g.status == 2).sum())}
C["cumulative_incidence_5y_by_tertile"] = cif
out["C_competing_risk"] = C
print("C", json.dumps(C, indent=1))

# ================= D: random-effects pooling of held-out C
r11 = json.loads((RESULTS / "11_multicohort_loco_composition_free" / "multicohort_loco.json").read_text())["nested_loco"]
r19 = json.loads((RESULTS / "19_model4_checks" / "model4_checks.json").read_text())["E_locked_specification"]["per_cohort"]


def dl(est):
    y = np.array([v[0] for v in est.values()]); se = np.array([(v[1][1] - v[1][0]) / 3.92 for v in est.values()])
    w = 1 / se ** 2; fixed = (w * y).sum() / w.sum(); Q = (w * (y - fixed) ** 2).sum(); k = len(y)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (se ** 2 + tau2); mu = (ws * y).sum() / ws.sum(); se_mu = np.sqrt(1 / ws.sum())
    tq = tdist.ppf(0.975, k - 2); pi = [mu - tq * np.sqrt(tau2 + se_mu ** 2), mu + tq * np.sqrt(tau2 + se_mu ** 2)]
    return {"pooled_C": float(mu), "ci": [float(mu - 1.96 * se_mu), float(mu + 1.96 * se_mu)], "tau2": float(tau2),
            "I2_percent": float(max(0.0, (Q - (k - 1)) / Q) * 100) if Q > 0 else 0.0, "Q": float(Q), "Q_p": float(chi2.sf(Q, k - 1)),
            "prediction_interval_95": [float(pi[0]), float(pi[1])], "k": k}


out["D_random_effects"] = {"procedure": dl({h: (v["C"], v["ci"]) for h, v in r11.items()}),
                           "locked_specification": dl({h: (v["C"], v["ci"]) for h, v in r19.items()})}
print("D", json.dumps(out["D_random_effects"], indent=1))

# ================= E: patient overlap inside GSE22762
def ged(fn):
    with gzip.open(DATA / fn, "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                return set(re.findall(r"GED\d+", line))


g570, g96, g97 = (ged(f"GSE22762-{p}_series_matrix.txt.gz") for p in ("GPL570", "GPL96", "GPL97"))
out["E_gse22762_patient_overlap"] = {"GPL570_patients": len(g570), "GPL96_patients": len(g96), "GPL97_patients": len(g97),
                                     "GPL570_and_GPL96_or_97": len(g570 & (g96 | g97)), "GPL96_equals_GPL97": g96 == g97}
print("E", out["E_gse22762_patient_overlap"])
write_json("22_reviewer_checks_2", "reviewer_checks_2.json", out)
