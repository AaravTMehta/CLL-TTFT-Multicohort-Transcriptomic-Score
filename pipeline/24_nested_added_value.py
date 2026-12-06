"""Step 24 — Fully nested added value of the Model 4 expression score in CLL-map (post hoc, Dec 6, 2026).

Why: step 22 A(2) fitted the clinical Cox layer by cross-validation on expression scores that were generated
BEFORE those splits (held-out leave-one-cohort-out scores). An ICGC patient's score came from a model trained with
DFCI outcomes and vice versa, so outcomes of patients in a test fold could have shaped the scores of training-fold
patients (external referee, Dec 5, 2026). Step 22 A(2) and step 23 F are therefore exploratory. This step replaces
them with a design in which no test-fold outcome reaches any part of the model.

Design (same folds and conventions as step 12, which already nests the separate 200-gene score):
  outer   10 x 5-fold CV over the 335 CLL-map patients, stratified by cohort x event (seeds 20261204 + r);
  expression score inside each outer training fold = Model 4's locked specification (composition-filtered genes,
          top 1,000 by stratified univariate score, stratified ridge Cox, penalty 1) fitted on the outer-training
          CLL-map patients PLUS the two microarray cohorts (GSE39671, GSE22762; never in any test fold), strata =
          ICGC / DFCI / GSE39671 / GSE22762 — i.e. Model 4's own recipe with the test patients removed;
  stacking the clinical layer is trained on OUT-OF-FOLD expression scores of the training patients (inner 5-fold
          inside the outer training fold), so it never sees an overfit score; test patients are scored by the
          model refitted on the whole outer training fold (scaled by the training patients' score mean / SD);
  clinical layer stratified ridge Cox (penalty 0.1, strata = cohort), training-median imputation, as step 12.
Comparators (identical folds): I = IGHV; I+EC = IGHV + the 8 published CLL-map expression clusters (Knisbacher
  2022; reference EC-m4); G = IGHV + 12 genomic lesions/mutations + age + sex; G+EC; each with and without X
  (the nested expression score); X alone.
Uncertainty: for each repeat the out-of-fold risks give one pooled cohort-stratified Harrell's C per model;
  patients are resampled within cohort (2,000 draws, seed 20261204) and the C difference is averaged over the 10
  repeats in each draw (as steps 16 and 22). This conditions on the fitted procedure (fold-split variation is
  averaged over repeats, not resampled).
Second, fully outcome-separated check (no CLL-map outcome used for the expression model at all): the same locked
  specification trained on the two microarray cohorts only; it scores every CLL-map patient once, so the clinical
  CV is free of any dependence by construction ("XA" models).
The locked specification's configuration (uni_1000_p1) was chosen in step 14 with all four cohorts' outcomes; this
analysis nests the gene screen and weights, not that configuration choice (stated as a limitation).
"""
import json
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from cllttft.paths import step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_variant
from cllttft.cox import ridge_cox_strat, univariate_score
from cllttft.validation import standardise, impute_train_median
from cllttft.cllmap import GENOMIC_PANEL
from cllttft.metrics import cindex_stratified

require("participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz",
        "gse39671_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv", "gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv")
SEED, B, REPEATS, K, PEN = 20261204, 2000, 10, 1000, 1.0
STEP = "24_nested_added_value"
OUT = step_dir(STEP)

DATA, clin, GENES, _ = load_variant("composition_free", include_cllmap=True)
ids = list(DATA["CLLMAP_ICGC"][0].index) + list(DATA["CLLMAP_DFCI"][0].index)
Z = np.vstack([DATA["CLLMAP_ICGC"][0].values, DATA["CLLMAP_DFCI"][0].values])
c = clin.loc[ids].copy()
T, E = c.time_years.values.astype(float), c.event.values.astype(float)
S = (c.cohort == "DFCI").astype(int).values
coh = c.cohort.values
MA = [DATA[k] for k in ("GSE39671", "GSE22762")]
ZM = np.vstack([d[0].values for d in MA]); TM = np.concatenate([d[1].time_years.values for d in MA])
EM = np.concatenate([d[1].event.values for d in MA]); SM = np.concatenate([np.full(len(MA[0][1]), 2), np.full(len(MA[1][1]), 3)])

EC = pd.get_dummies(c.expression_cluster, prefix="EC").astype(float)
EC_COLS = [k for k in EC.columns if k != "EC_EC-m4"]          # largest M-CLL cluster as reference (as step 22)
EC.loc[c.expression_cluster.isna(), :] = np.nan
c = c.join(EC)
CL = {"I": ["U_CLL"], "I_EC": ["U_CLL"] + EC_COLS, "G": GENOMIC_PANEL, "G_EC": GENOMIC_PANEL + EC_COLS}
print("CLL-map", len(c), "events", int(E.sum()), "| genes", len(GENES), "| clusters", c.expression_cluster.value_counts().to_dict())


def expr_fit(rows, micro=True):
    """Locked specification on CLL-map rows (+ microarray cohorts). Returns scorer for CLL-map row indices."""
    Zt, Tt, Et, St = Z[rows], T[rows], E[rows], S[rows]
    if micro:
        Zt, Tt, Et, St = np.vstack([Zt, ZM]), np.concatenate([Tt, TM]), np.concatenate([Et, EM]), np.concatenate([St, SM])
    idx = np.argsort(-np.abs(univariate_score(Zt, Tt, Et, St)), kind="stable")[:K]
    b = ridge_cox_strat(Zt[:, idx], Tt, Et, St, PEN)
    return lambda r: Z[r][:, idx] @ b


def expr_nested(tr, seed):
    """OOF score for training rows (inner 5-fold) and the outer-test scorer refitted on all training rows."""
    oof = np.zeros(len(tr))
    for itr, ite in StratifiedKFold(5, shuffle=True, random_state=seed).split(tr, S[tr] * 2 + E[tr]):
        f = expr_fit(tr[itr]); r = f(tr[ite]); oof[ite] = (r - r.mean()) / r.std()
    f = expr_fit(tr); full_tr = f(tr)
    return oof, lambda te: (f(te) - full_tr.mean()) / full_tr.std()


def clinical(tr, te, A_tr, A_te):
    a, b = impute_train_median(A_tr, A_te); a, b = standardise(a, b)
    return b @ ridge_cox_strat(a, T[tr], E[tr], S[tr], 0.1)


# fully outcome-separated score: microarray cohorts only (no CLL-map outcomes), one fit
idxA = np.argsort(-np.abs(univariate_score(ZM, TM, EM, SM)), kind="stable")[:K]
bA = ridge_cox_strat(ZM[:, idxA], TM, EM, SM, PEN)
XA = Z[:, idxA] @ bA
XA = pd.Series(XA, index=ids).groupby(coh).transform(lambda v: (v - v.mean()) / v.std()).values   # expression-only scaling

MODELS = ["X", "XA"] + [m for k in CL for m in (k, k + "_X", k + "_XA")]
oof_rows = []
for r in range(REPEATS):
    for fold, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=SEED + r).split(Z, S * 2 + E)):
        oof_x, score_te = expr_nested(tr, SEED + 100 * r + fold)
        x_te = score_te(te)
        risk = {"X": x_te, "XA": XA[te]}
        for k, cols in CL.items():
            A = c[cols].values.astype(float)
            risk[k] = clinical(tr, te, A[tr], A[te])
            risk[k + "_X"] = clinical(tr, te, np.c_[A[tr], oof_x], np.c_[A[te], x_te])
            risk[k + "_XA"] = clinical(tr, te, np.c_[A[tr], XA[tr]], np.c_[A[te], XA[te]])
        oof_rows.append(pd.DataFrame({m: (v - v.mean()) / v.std() for m, v in risk.items()}, index=[ids[i] for i in te])
                        .assign(repeat=r, fold=fold))
    print("repeat", r, "done", flush=True)
oof = pd.concat(oof_rows).rename_axis("participant_id")
oof.to_csv(OUT / "oof_risks.csv", float_format="%.10g")

# ---- pooled cohort-stratified C per repeat, bootstrap of differences
R = {r: oof[oof["repeat"] == r].loc[ids, MODELS].values for r in range(REPEATS)}


def c_all(idx):
    return {m: float(np.mean([cindex_stratified(T[idx], E[idx], R[r][idx, j], coh[idx]) for r in range(REPEATS)]))
            for j, m in enumerate(MODELS)}


allidx = np.arange(len(ids))
Cv = c_all(allidx)
Cv_rep = {m: [float(cindex_stratified(T, E, R[r][:, j], coh)) for r in range(REPEATS)] for j, m in enumerate(MODELS)}
PAIRS = [(k + "_X", k) for k in CL] + [(k + "_XA", k) for k in CL] + [("X", "I_EC"), ("X", "G_EC"), ("X", "I"), ("X", "G")]
rng = np.random.default_rng(SEED)
groups = [np.where(coh == k)[0] for k in np.unique(coh)]
draws = {p: [] for p in PAIRS}
for _ in range(B):
    idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
    cc = c_all(idx)
    for p in PAIRS:
        draws[p].append(cc[p[0]] - cc[p[1]])
diff = {f"{a}-{b}": {"dC": Cv[a] - Cv[b], "ci": [float(np.percentile(draws[(a, b)], 2.5)), float(np.percentile(draws[(a, b)], 97.5))],
                     "frac_repeats_positive": float(np.mean(np.array(Cv_rep[a]) > np.array(Cv_rep[b]))),
                     "range_over_repeats": [float(min(np.array(Cv_rep[a]) - np.array(Cv_rep[b]))), float(max(np.array(Cv_rep[a]) - np.array(Cv_rep[b])))]}
        for a, b in PAIRS}
res = {"design": "outer 10 x 5-fold CV (CLL-map, stratified cohort x event); locked-specification expression model refitted inside "
                 "each outer training fold with the microarray cohorts added; inner 5-fold OOF scores for stacking",
       "n": int(len(ids)), "events": int(E.sum()), "n_genes_pool": len(GENES), "k_genes": K, "penalty": PEN,
       "C_mean_over_repeats": Cv, "C_by_repeat": Cv_rep, "differences": diff,
       "model_key": {"X": "nested expression score (Model 4 locked specification refitted without test patients)",
                     "XA": "expression score trained on GSE39671 + GSE22762 only (no CLL-map outcomes)",
                     "I": "IGHV", "I_EC": "IGHV + CLL-map expression clusters", "G": "IGHV + 12 genomic lesions/mutations + age + sex",
                     "G_EC": "G + expression clusters", "_X / _XA": "plus that expression score (stacked, out-of-fold)"},
       "replaces": "step 22 A(2) cv_differences and step 23 F (non-nested; now labelled exploratory)"}
write_json(STEP, "nested_added_value.json", res)
print(json.dumps({"C": {k: round(v, 3) for k, v in Cv.items()},
                  "diff": {k: (round(v["dC"], 3), [round(x, 3) for x in v["ci"]]) for k, v in diff.items()}}, indent=1))
