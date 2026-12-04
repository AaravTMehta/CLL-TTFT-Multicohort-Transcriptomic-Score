"""Step 12 — Does expression add to IGHV + genomics? Integrated TTFT model in CLL-map (n = 335; 333 with genomics).

All steps inside each training fold (10 x 5-fold CV stratified by cohort x event, and ICGC<->DFCI LOCO):
  expression model  = stratified ridge Cox on the top-k genes by stratified univariate score (k, pen fixed
                      from O2's microarray-independent default: k = 200, pen = 1) — optionally with the two
                      microarray cohorts added as extra training strata (they never appear in test folds);
  stacking          = the expression score used to fit the combined model is OUT-OF-FOLD within the
                      training fold (inner 5-fold), so the combined Cox never sees an overfit score.
Models compared on identical folds:
  G  IGHV + full genomics + age + sex (= O1 B3)
  X  expression score only
  XM expression score, trained with microarray cohorts added
  GX G + expression score
  GXM G + expression score (microarray-augmented)
  I  IGHV only;  IX IGHV + expression score
Paired fold-level differences (GX - G) are reported with the fraction of repeats where GX > G.
Also writes the out-of-fold and LOCO risks (oof_risks.csv, loco_risks.csv) for the bootstrap in step 16.
"""
import json
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from cllttft.paths import step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_variant
from cllttft import cli
from cllttft.cox import ridge_cox_strat, univariate_score
from cllttft.validation import cidx, standardise, impute_train_median
from cllttft.cllmap import GENOMIC_PANEL

require("participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
A = cli.parse()
DATA, clin, GENES, _ = load_variant(A.variant, include_cllmap=True)
ids = list(DATA["CLLMAP_ICGC"][0].index) + list(DATA["CLLMAP_DFCI"][0].index)
Z = np.vstack([DATA["CLLMAP_ICGC"][0].values, DATA["CLLMAP_DFCI"][0].values])
c = clin.loc[ids]
T, E = c.time_years.values, c.event.values.astype(float)
S = (c.cohort == "DFCI").astype(int).values
MA = [DATA[k] for k in ("GSE39671", "GSE22762")]
GCOLS = GENOMIC_PANEL
G = c[GCOLS].values.astype(float)
K, PEN = 200, 1.0


def expr_fit(tr, micro):
    Zt, Tt, Et, St = Z[tr], T[tr], E[tr], S[tr]
    if micro:
        Zt = np.vstack([Zt] + [d[0].values for d in MA]); Tt = np.concatenate([Tt] + [d[1].time_years.values for d in MA])
        Et = np.concatenate([Et] + [d[1].event.values for d in MA]); St = np.concatenate([St, np.full(len(MA[0][1]), 2), np.full(len(MA[1][1]), 3)])
    idx = np.argsort(-np.abs(univariate_score(Zt, Tt, Et, St)), kind="stable")[:K]
    b = ridge_cox_strat(Zt[:, idx], Tt, Et, St, PEN)
    return lambda rows: Z[rows][:, idx] @ b


def expr_oof(tr, micro, seed):
    """Out-of-fold expression score for the training rows (inner 5-fold) + full-fit score for scoring new rows."""
    oof = np.zeros(len(tr))
    for itr, ite in StratifiedKFold(5, shuffle=True, random_state=seed).split(tr, S[tr] * 2 + E[tr]):
        f = expr_fit(tr[itr], micro); r = f(tr[ite]); oof[ite] = (r - r.mean()) / r.std()
    return oof, expr_fit(tr, micro)


def combined(tr, te, cols_tr, cols_te):
    a, b = impute_train_median(cols_tr, cols_te); a, b = standardise(a, b)
    w = ridge_cox_strat(a, T[tr], E[tr], S[tr], 0.1)
    return b @ w


def run_split(tr, te, seed):
    out = {}
    g_tr, g_te = G[tr], G[te]
    out["G"] = combined(tr, te, g_tr, g_te)
    out["I"] = combined(tr, te, g_tr[:, :1], g_te[:, :1])
    for micro, tag in ((False, ""), (True, "M")):
        oof, f = expr_oof(tr, micro, seed)
        full_tr = f(tr); x_te = (f(te) - full_tr.mean()) / full_tr.std()
        out["X" + tag] = x_te
        out["GX" + tag] = combined(tr, te, np.c_[g_tr, oof], np.c_[g_te, x_te])
        if not micro:
            out["IX"] = combined(tr, te, np.c_[g_tr[:, :1], oof], np.c_[g_te[:, :1], x_te])
    return {k: cidx(T[te], E[te], v) for k, v in out.items()}, out


res = {"cv": [], "loco": {}}
strata = S * 2 + E
oof_rows, loco_rows = [], []
for r in range(10):
    for f_, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=20261204 + r).split(Z, strata)):
        cs, risks = run_split(tr, te, r)
        res["cv"].append(cs)
        # out-of-fold risks, z-scored within the test fold (each fold's model has its own scale); used by step 16
        oof_rows.append(pd.DataFrame({m: (v - v.mean()) / v.std() for m, v in risks.items()}, index=[ids[i] for i in te])
                        .assign(repeat=r, fold=f_))
    print("repeat", r, pd.DataFrame(res["cv"][-5:]).mean().round(3).to_dict(), flush=True)
for held, code in (("ICGC", 0), ("DFCI", 1)):
    te = np.where(S == code)[0]
    res["loco"][held], risks = run_split(np.where(S != code)[0], te, 99)
    loco_rows.append(pd.DataFrame(risks, index=[ids[i] for i in te]).assign(heldout=held))
cv = pd.DataFrame(res["cv"])
summary = {m: {"mean": float(cv[m].mean()), "sd": float(cv[m].std())} for m in cv}
for a_, b_ in (("GX", "G"), ("GXM", "G"), ("IX", "I"), ("XM", "X")):
    d = cv[a_] - cv[b_]
    summary[f"{a_}-{b_}"] = {"mean_diff": float(d.mean()), "frac_folds_positive": float((d > 0).mean()),
                             "approx_95ci": [float(d.mean() - 1.96 * d.std() / np.sqrt(len(d) / 5)), float(d.mean() + 1.96 * d.std() / np.sqrt(len(d) / 5))]}
res["summary"] = summary
res["note_ci"] = ("approx_95ci treats the 10 repeats as independent units (SD of fold differences / sqrt(10)); "
                  "indicative only - replace with a bootstrap of the whole CV procedure before publication")
print(json.dumps(summary, indent=1)); print("LOCO", json.dumps(res["loco"], indent=1))
write_json("12_integrated_cllmap" + A.sfx, "integrated_cllmap.json", res)
OUT = step_dir("12_integrated_cllmap" + A.sfx)
pd.concat(oof_rows).rename_axis("participant_id").to_csv(OUT / "oof_risks.csv", float_format="%.10g")
pd.concat(loco_rows).rename_axis("participant_id").to_csv(OUT / "loco_risks.csv", float_format="%.10g")
