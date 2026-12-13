"""Step 29 — Checks requested in the pre-coauthor review (post hoc, Dec 13, 2026). No model is refitted.

A  Missing data in CLL-map: which patients lack IGHV status and which lack genomic data (are they the same?).
B  Attenuation vs sample size: the score's hazard ratio adjusted for IGHV + 12 genomic lesions + age + sex,
   (1) in all complete cases and (2) restricted to the 291 patients who also have epitype and epiCMIT, without
   the methylation markers. Separates the effect of adding the markers from the effect of the smaller sample.
C  IGHV subgroups: Harrell's C of the held-out score within IGHV-mutated and -unmutated patients with 95% CIs
   (2,000 bootstrap resamples within cohort), and the per-SD hazard ratio in each subgroup from the interaction
   model (score × IGHV, cohort strata) with 95% CIs.
Score: held-out Model 4 procedure score (step 11, composition-filtered), z-scored within each CLL-map cohort, as in
steps 13 and 22.
"""
import warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from cllttft.paths import RESULTS, write_json
from cllttft.cllmap import cohort, GENOMIC_PANEL

warnings.filterwarnings("ignore")
SEED, B = 20261213, 2000
c = cohort()
r = pd.concat([pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_CLLMAP_{k}.csv", index_col=0).risk
               for k in ("ICGC", "DFCI")])
c["score_z"] = r.reindex(c.index)
c["score_z"] = c.groupby("cohort").score_z.transform(lambda s: (s - s.mean()) / s.std())
c["cll_epitype"] = c.cll_epitype.where(c.cll_epitype.isin(["n-CLL", "i-CLL", "m-CLL"]))
out = {}

# A
gen_cols = [g for g in GENOMIC_PANEL if g not in ("U_CLL", "age", "male")]
no_ighv = set(c.index[c.U_CLL.isna()])
no_gen = set(c.index[c[gen_cols].isna().any(axis=1)])
out["A_missing"] = {"n": int(len(c)), "missing_IGHV": len(no_ighv), "missing_genomics": len(no_gen),
                    "same_patients": no_ighv == no_gen, "either": len(no_ighv | no_gen),
                    "missing_epitype_or_epiCMIT": int((c.cll_epitype.isna() | c.epicmit.isna()).sum())}


def cox(d, cols):
    f = CoxPHFitter().fit(d[cols + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])
    s = f.summary.loc["score_z"]
    return {"n": int(len(d)), "events": int(d.event.sum()),
            "HR": [float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])], "p": float(s["p"])}


# B
cols = ["score_z"] + GENOMIC_PANEL
d_all = c[cols + ["time_years", "event", "cohort"]].dropna()
epi_ok = c.cll_epitype.notna() & c.epicmit.notna()
d_epi = c[epi_ok][cols + ["time_years", "event", "cohort"]].dropna()
out["B_attenuation"] = {"IGHV_12lesions_age_sex_all": cox(d_all, cols), "IGHV_12lesions_age_sex_same_291_as_epigenetic_model": cox(d_epi, cols)}

# C
rng = np.random.default_rng(SEED)
def C(d):
    return float(concordance_index(d.time_years, -d.score_z, d.event))
sub = {}
for lab, val in (("mutated", 0.0), ("unmutated", 1.0)):
    d = c[c.U_CLL == val].dropna(subset=["score_z"])
    groups = [np.where(d.cohort.values == k)[0] for k in ("ICGC", "DFCI")]
    bs = [C(d.iloc[np.concatenate([rng.choice(g, len(g)) for g in groups])]) for _ in range(B)]
    sub[lab] = {"n": int(len(d)), "events": int(d.event.sum()), "C": C(d), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]}
di = c.dropna(subset=["U_CLL", "score_z"]).copy()
di["score_x_U"] = di.score_z * di.U_CLL
f = CoxPHFitter().fit(di[["score_z", "U_CLL", "score_x_U", "time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])
b, V = f.params_, f.variance_matrix_
for lab, w in (("mutated", np.array([1, 0, 0])), ("unmutated", np.array([1, 0, 1]))):
    idx = ["score_z", "U_CLL", "score_x_U"]
    est = float(w @ b[idx].values); se = float(np.sqrt(w @ V.loc[idx, idx].values @ w))
    sub[lab]["HR_interaction_model"] = [float(np.exp(est)), float(np.exp(est - 1.96 * se)), float(np.exp(est + 1.96 * se))]
sub["interaction_p"] = float(f.summary.loc["score_x_U", "p"])
sub["tertile_rule"] = "Figure 3 tertiles: cut points within each CLL-map cohort over all patients (step 13), not within IGHV subgroup"
out["C_ighv_subgroups"] = sub
write_json("29_prereview_checks", "prereview_checks.json", out)
import json; print(json.dumps(out, indent=1))
