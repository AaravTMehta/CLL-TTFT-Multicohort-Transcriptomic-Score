"""Step 07 — WP5 fully nested gene ranking (pre-registered, OSF u5fsh). Run Dec 4, 2026.

The Model 1 selection procedure is repeated inside every outer training fold so that no test patient influences
gene choice: 10 repeats x 5 folds of GSE39671 (stratified by event, seed 20261202). Inside each outer training set:
150 bootstrap resamples; in each, the 100 most variable genes of the resample are standardised and a ridge Cox
model (penalizer 1.0, lifelines scale, Efron ties) is fitted; genes are ranked as in
legacy/june2026_pipeline/05_stability_selection.py (selection frequency, then sign consistency, then mean |coef|),
the top 30 are kept, and a ridge Cox (penalizer 1.0) on those 30 genes, standardised on the outer training set,
scores the outer test fold. Reported: mean, SD and 2.5-97.5 percentile of the outer-fold Harrell's C (lifelines),
next to the earlier 5-fold estimate disclosed in the pre-registration (0.6615 +/- 0.0395) and the Nov 26 E04
estimate (0.6718 +/- 0.0575).
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv
from cllttft.paths import write_json
from cllttft.inputs import require
from cllttft.microarray import load_cohort
from cllttft.metrics import cindex_lifelines

require("gse39671_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv")
SEED, N_BOOT, POOL, TOPN, PEN = 20261202, 150, 100, 30, 1.0
X, y = load_cohort("gse39671")
XV, T, E = X.values, y.time_years.values, y.event.values.astype(bool)
GENES = np.array(X.columns)


def ridge(Z, t, e):
    return CoxPHSurvivalAnalysis(alpha=PEN * len(t), ties="efron").fit(Z, Surv.from_arrays(e, t)).coef_


def rank_genes(tr, rng):
    n = len(tr)
    sel, pos, neg, abssum = {}, {}, {}, {}
    ok = 0
    for _ in range(N_BOOT):
        b = tr[rng.integers(0, n, n)]
        if E[b].sum() == 0:
            continue
        Xb = XV[b]; idx = np.argsort(-Xb.var(axis=0, ddof=1), kind="stable")[:POOL]
        Zb = (Xb[:, idx] - Xb[:, idx].mean(0)) / np.where(Xb[:, idx].std(0) == 0, 1, Xb[:, idx].std(0))
        coef = ridge(Zb, T[b], E[b]); ok += 1
        for g, c in zip(GENES[idx], coef):
            if abs(c) > 1e-8:
                sel[g] = sel.get(g, 0) + 1; abssum[g] = abssum.get(g, 0) + abs(c)
                pos[g] = pos.get(g, 0) + (c > 0); neg[g] = neg.get(g, 0) + (c < 0)
    df = pd.DataFrame({"sel": pd.Series(sel) / ok, "pos": pd.Series(pos) / ok, "neg": pd.Series(neg) / ok,
                       "abs": pd.Series(abssum) / pd.Series(sel)})
    df["sign"] = df[["pos", "neg"]].max(axis=1)
    df = df.sort_values(["sel", "sign", "abs"], ascending=[False, False, False], kind="stable")
    return list(df.index[:TOPN])


rows = []
for r in range(10):
    rng = np.random.default_rng(SEED + r)
    for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=SEED + r).split(XV, E)):
        genes = rank_genes(tr, rng)
        gi = [int(np.where(GENES == g)[0][0]) for g in genes]
        mu, sd = XV[tr][:, gi].mean(0), XV[tr][:, gi].std(0)
        sd = np.where(sd == 0, 1, sd)
        b = ridge((XV[tr][:, gi] - mu) / sd, T[tr], E[tr])
        risk = ((XV[te][:, gi] - mu) / sd) @ b
        rows.append({"repeat": r, "fold": f, "C": cindex_lifelines(T[te], E[te], risk), "genes": genes})
    print(f"repeat {r + 1}/10  mean C so far {np.mean([x['C'] for x in rows]):.4f}", flush=True)
C = np.array([x["C"] for x in rows])
from collections import Counter  # noqa: E402
freq = Counter(g for x in rows for g in x["genes"])
model1_genes = set(pd.read_csv(__import__("cllttft.paths", fromlist=["MODELS"]).MODELS / "model1_locked" /
                               "compact_cox_elastic_net_coefficients_gse39671.csv").gene)
out = {"n": int(len(T)), "events": int(E.sum()), "folds": len(rows), "mean_C": float(C.mean()), "sd_C": float(C.std(ddof=1)),
       "pct_2.5_97.5": [float(np.percentile(C, 2.5)), float(np.percentile(C, 97.5))],
       "repeat_means": [float(np.mean([x["C"] for x in rows if x["repeat"] == r])) for r in range(10)],
       "earlier_estimates": {"sept2026_whole_development_nested_5fold": [0.6615, 0.0395], "nov26_E04_disclosed": [0.6718, 0.0575]},
       "gene_selection_frequency_top40": {g: n / len(rows) for g, n in freq.most_common(40)},
       "mean_overlap_with_model1_genes": float(np.mean([len(set(x["genes"]) & model1_genes) for x in rows]))}
print({k: v for k, v in out.items() if k != "gene_selection_frequency_top40"})
write_json("07_nested_ranking", "nested_ranking.json", out)
