"""Step 08 — WP2a external validation in GSE22762 U133A + U133B (pre-registered, OSF u5fsh WP2; Addendum 1 vepmd).
Rebuilt Dec 4, 2026 (original Dec 2 script lost; recorded: 31 patients / 21 events; Model 1 C 0.686 (0.526-0.825),
Model 2 0.715 (0.551-0.861), difference +0.029 (-0.054 to +0.114); median-split HR M1 2.45 (0.92-6.57), log-rank
p 0.065; M2 3.54 (1.27-9.89), p 0.010).

Cohort: the 44 GSE22762 patients profiled on paired U133A (GPL96) + U133B (GPL97) arrays; none overlap the 70 GPL570
patients. 31 have time to treatment (event = GEO "treatment status"; time = "time to treatment (days)" / 365.25).
Expression: U133A and U133B probes are pooled per patient (joined by patient code GEDxxx); every probe counts for
every gene it is annotated to ("A///B" -> A and B); gene = median over its probes. This is the rule that
reproduces the Dec 2 record (checked Dec 4: first-symbol or A-preferred variants give C 0.666-0.689 for Model 1).
Scoring: locked weights, genes z-scored within this cohort, unmeasured genes = 0. 5,000 bootstrap resamples,
seed 20261202; median-split HR (Cox) and log-rank test.

POST HOC addition: Models 3 and 4 were developed on Dec 4 WITHOUT these 31 patients (their training used only the
70 GPL570 GSE22762 patients), so this is a separate test set for them, from the same study and centre.
"""
import warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from cllttft.paths import write_json
from cllttft.inputs import require
from cllttft.geo import read_series_matrix, probe_to_gene
from cllttft.models import model1, model2, model3, model4, score
from cllttft.metrics import cindex_lifelines

warnings.filterwarnings("ignore")
require("GSE22762-GPL96_series_matrix.txt.gz", "GSE22762-GPL97_series_matrix.txt.gz", "GPL96.annot.gz", "GPL97.annot.gz")
SEED, B = 20261202, 5000
XA, SA = read_series_matrix("GSE22762-GPL96_series_matrix.txt.gz")
XB, SB = read_series_matrix("GSE22762-GPL97_series_matrix.txt.gz")
pidA, pidB = SA.title.str.extract(r"(GED\d+)")[0], SB.title.str.extract(r"(GED\d+)")[0]
XA.columns, XB.columns = pidA.loc[XA.columns].values, pidB.loc[XB.columns].values
parts = []
for Xp, ann in ((XA, "GPL96.annot.gz"), (XB, "GPL97.annot.gz")):
    m = probe_to_gene(ann, all_symbols=True); m = m[m.index.isin(Xp.index)]
    parts.append(Xp.loc[m.index, pidA.values].set_axis(m.values, axis=0))
X = pd.concat(parts).groupby(level=0).median().T          # pooled U133A + U133B probes, median per gene
pidA = pd.Series(pidA.values, index=SA.index)
S = SA.set_index(pidA.loc[SA.index].values)
keep = S.index[S["time to treatment (days)"].ne("NA") & S["treatment status (censoring day)"].isin(["0", "1"])]
X, S = X.loc[keep], S.loc[keep]
T = S["time to treatment (days)"].astype(float).values / 365.25
E = S["treatment status (censoring day)"].astype(int).values
assert len(T) == 31 and E.sum() == 21, (len(T), E.sum())

MODELS = {"model1": (model1(), "registered"), "model2": (model2(), "registered"),
          "model3": (model3(), "post hoc, not used in training"), "model4_main": (model4(), "post hoc, not used in training")}
rng = np.random.default_rng(SEED)
idx = [rng.integers(0, len(T), len(T)) for _ in range(B)]
risk, out = {}, {"n": int(len(T)), "events": int(E.sum()), "n_genes_joined": int(X.shape[1]), "models": {}}
for name, (m, status) in MODELS.items():
    s, n = score(X, m, mode="within"); s = s.values; risk[name] = s
    bs = np.array([cindex_lifelines(T[i], E[i], s[i]) for i in idx])
    hi = (s > np.median(s)).astype(int)
    cph = CoxPHFitter().fit(pd.DataFrame({"hi": hi, "t": T, "e": E}), "t", "e")
    lr = logrank_test(T[hi == 1], T[hi == 0], E[hi == 1], E[hi == 0])
    out["models"][name] = {"status": status, "genes_measured": n, "genes_in_model": int(len(m)),
                           "C": cindex_lifelines(T, E, s), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                           "median_split_HR": [float(np.exp(cph.params_["hi"])), *map(float, np.exp(cph.confidence_intervals_.loc["hi"]))],
                           "logrank_p": float(lr.p_value)}
    r = out["models"][name]
    print(f"{name:12s} genes {n:4d}/{len(m):4d}  C {r['C']:.3f} ({r['ci'][0]:.3f}-{r['ci'][1]:.3f})  HR {r['median_split_HR'][0]:.2f}  p {r['logrank_p']:.3f}")
for a, b in (("model2", "model1"), ("model4_main", "model1")):
    d = np.array([cindex_lifelines(T[i], E[i], risk[a][i]) - cindex_lifelines(T[i], E[i], risk[b][i]) for i in idx])
    out[f"{a}-{b}"] = {"diff": out["models"][a]["C"] - out["models"][b]["C"], "ci": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]}
    print(f"{a} - {b}: {out[f'{a}-{b}']['diff']:+.3f} ({out[f'{a}-{b}']['ci'][0]:+.3f} to {out[f'{a}-{b}']['ci'][1]:+.3f})")
out["score_correlation_m1_m2"] = float(np.corrcoef(risk["model1"], risk["model2"])[0, 1])
write_json("08_u133ab_external_validation", "u133ab_external_validation.json", out)
