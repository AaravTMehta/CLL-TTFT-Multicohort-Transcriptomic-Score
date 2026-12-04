"""Step 03 — WP1 random-signature specificity test (pre-registered, OSF u5fsh). Rebuilt Dec 4, 2026.

The original Dec 2 script was not committed and was lost; this re-implementation follows the registered
method. Random draws cannot match the Dec 2 run draw-for-draw, so null summaries can differ from the
recorded values (null A mean 0.558, p 0.005; null B mean 0.721, p 0.55) by Monte Carlo error only.
Result of the rebuild: identical to the Dec 2 record (see results/03_random_signature_null).

Method: 1,000 random 30-gene sets per null, seed 20261202.
  Null A: genes drawn from all genes measured in both cohorts.
  Null B: genes drawn from the 100 most variable development (GSE39671) genes among those.
Each set: standardise with development mean/SD, ridge Cox (lifelines CoxPHFitter, penalizer 1.0, l1_ratio 0 — the software used for the locked model) on
GSE39671 (n = 130), score GSE22762 (n = 70) with development standardisation, Harrell's C (lifelines).
Empirical p = (#random C >= observed + 1) / (1,000 + 1). Sanity gate: the same fit on the locked 30 genes
must reproduce the locked external linear predictor.
"""
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import warnings
from lifelines import CoxPHFitter
from cllttft.paths import step_dir, write_json
from cllttft.inputs import require
from cllttft.microarray import load_cohort
from cllttft.models import model1, score
from cllttft.metrics import cindex_lifelines

require("gse39671_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv",
        "gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv")
SEED, N, K, PEN = 20261202, 1000, 30, 1.0
Xd, yd = load_cohort("gse39671"); Xe, ye = load_cohort("gse22762")
common = sorted(set(Xd.columns) & set(Xe.columns))
Xd, Xe = Xd[common], Xe[common]
warnings.filterwarnings("ignore")


def ext_c(genes):
    mu, sd = Xd[genes].mean(), Xd[genes].std(ddof=0)
    Zd, Ze = (Xd[genes] - mu) / sd, (Xe[genes] - mu) / sd
    df = Zd.assign(time_years=yd.time_years.values, event=yd.event.values)
    b = CoxPHFitter(penalizer=PEN, l1_ratio=0.0).fit(df, "time_years", "event").params_.loc[genes].values
    return cindex_lifelines(ye.time_years, ye.event, Ze.values @ b), b


m1 = model1()
c_obs_locked = cindex_lifelines(ye.time_years, ye.event, score(Xe, m1, mode="dev")[0])
c_refit, b_refit = ext_c(list(m1.index))
gate = {"C_locked": c_obs_locked, "C_refit": c_refit, "max_abs_weight_diff": float(np.abs(b_refit - m1.weight.values).max())}
assert abs(c_refit - c_obs_locked) < 1e-9 and gate["max_abs_weight_diff"] < 1e-6, gate

top100 = list(Xd.var().sort_values(ascending=False).index[:100])
pools = {"A_genome_wide": common, "B_top100_variance": top100}
rng = np.random.default_rng(SEED)
out = {"sanity_gate": gate, "observed_C": c_obs_locked, "n_draws": N, "seed": SEED,
       "signature_genes_in_top100": int(sum(g in top100 for g in m1.index)), "nulls": {}}
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
for ax, (name, pool) in zip(axs, pools.items()):
    cs = np.array([ext_c(list(rng.choice(pool, K, replace=False)))[0] for _ in range(N)])
    k = int((cs >= c_obs_locked).sum())
    out["nulls"][name] = {"pool_size": len(pool), "null_mean": float(cs.mean()), "null_sd": float(cs.std(ddof=1)),
                          "null_95th": float(np.percentile(cs, 95)), "n_ge_observed": k, "empirical_p": (k + 1) / (N + 1)}
    np.save(step_dir("03_random_signature_null") / f"null_{name}.npy", cs)
    ax.hist(cs, bins=40, color="#a0aec0"); ax.axvline(c_obs_locked, color="#c53030", lw=2)
    ax.set_title(f"{name.replace('_', ' ')}  (p = {(k + 1) / (N + 1):.3f})", fontsize=9); ax.set_xlabel("External C (GSE22762)")
fig.tight_layout(); fig.savefig(step_dir("03_random_signature_null") / "random_null.png", dpi=200)
print(out)
write_json("03_random_signature_null", "random_signature_null.json", out)
