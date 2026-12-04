"""Step 05 — WP2b external validation of locked Models 1 and 2 in CLL-map RNA-seq (ICGC + DFCI, n = 335,
178 events). Pre-registered (OSF u5fsh WP2; Addendum 1 vepmd). Rebuilt Dec 4, 2026 (original Dec 2 script lost;
recorded: Model 1 pooled C 0.613 (0.561-0.661), ICGC 0.602, DFCI 0.688; Model 2 0.624 (0.572-0.674),
ICGC 0.615, DFCI 0.693; difference +0.011 (-0.005 to +0.029)).

Scoring: locked weights unchanged; RNA-seq gene = sum of TPM over rows with the exact symbol (old alias only if
no exact row), log2(TPM + 1); genes z-scored within each cohort (ICGC, DFCI); unmeasured genes = 0.
Pooled C = Harrell's C over pairs within the same cohort (cohort-stratified). 95% CIs: 5,000 bootstrap
resamples within cohort, seed 20261202; the Model 2 - Model 1 difference uses the same resamples.
"""
import numpy as np
import pandas as pd
from sksurv.metrics import concordance_index_censored
from cllttft.paths import write_json
from cllttft.inputs import require
from cllttft import cllmap
from cllttft.models import model1, model2, score

require("participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
SEED, B = 20261202, 5000
c = cllmap.cohort()
models = {"model1": model1(), "model2": model2()}
genes = sorted(set(models["model1"].index) | set(models["model2"].index))
X, mapping = cllmap.log2tpm_for_genes(c.index, genes)

risk, measured = {}, {}
for name, m in models.items():
    parts = []
    for coh, ids in c.groupby("cohort").groups.items():
        s, n = score(X.loc[ids], m, mode="within"); parts.append(s); measured[name] = n
    risk[name] = pd.concat(parts).loc[c.index].values
T, E, S = c.time_years.values, c.event.values.astype(bool), c.cohort.values


def counts(t, e, r):
    """(concordant, discordant, tied-in-risk) comparable-pair counts."""
    return np.array(concordance_index_censored(e, t, r)[1:4], float)


def pooled(idx_by_cohort, r):
    tot = sum(counts(T[i], E[i], r[i]) for i in idx_by_cohort)
    return (tot[0] + 0.5 * tot[2]) / tot.sum()


groups = [np.where(S == k)[0] for k in sorted(set(S))]
rng = np.random.default_rng(SEED)
boots = [[rng.choice(g, len(g), replace=True) for g in groups] for _ in range(B)]
out = {"n": int(len(c)), "events": int(E.sum()), "gene_mapping": mapping}
bc = {}
for name in models:
    r = risk[name]
    bc[name] = np.array([pooled(bi, r) for bi in boots])
    out[name] = {"genes_measured": measured[name], "genes_in_model": int(len(models[name])),
                 "pooled_C": pooled(groups, r), "pooled_ci": [float(np.percentile(bc[name], 2.5)), float(np.percentile(bc[name], 97.5))],
                 "by_cohort": {}}
    for k, g in zip(sorted(set(S)), groups):
        cc = np.array([pooled([bi[[*sorted(set(S))].index(k)]], r) for bi in boots])
        out[name]["by_cohort"][k] = {"n": int(len(g)), "events": int(E[g].sum()), "C": pooled([g], r),
                                     "ci": [float(np.percentile(cc, 2.5)), float(np.percentile(cc, 97.5))]}
d = bc["model2"] - bc["model1"]
out["model2_minus_model1"] = {"diff": out["model2"]["pooled_C"] - out["model1"]["pooled_C"],
                              "ci": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]}
out["score_correlation"] = float(np.corrcoef(risk["model1"], risk["model2"])[0, 1])
print({k: v for k, v in out.items() if k != "gene_mapping"})
write_json("05_cllmap_external_validation", "cllmap_external_validation.json", out)
