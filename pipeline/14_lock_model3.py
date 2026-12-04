"""Step 14 — Lock the final multicohort model (Model 3). Locked Dec 4, 2026; NOT pre-registered.

Selection rule (same as the inner rule in step 11): highest mean plain-LOCO C across the four cohorts; any
configuration within 0.005 of the best with fewer genes wins; remaining ties -> higher mean C.
Result: all_200_p1 = 200 genes ranked by average within-cohort variance, stratified ridge Cox (penalizer 1).
Final fit: all four cohorts pooled (535 patients, 280 events), genes z-scored within cohort, strata = cohort.

Re-running writes the regenerated lock to results/14_lock_model3/ and checks it against models/model3_locked/
(never overwritten). Honest performance is the nested estimate from step 11, not the apparent C below.
"""
import json
import numpy as np
import pandas as pd
from cllttft.paths import RESULTS, MODELS, step_dir, write_json
from cllttft.inputs import sha256
from cllttft.harmonize import load_all
from cllttft.cox import ridge_cox_strat
from cllttft.metrics import cindex

o2 = json.loads((RESULTS / "11_multicohort_loco" / "multicohort_loco.json").read_text())
mean = {k: float(np.mean(list(v.values()))) for k, v in o2["plain_loco"].items()}
n_genes = lambda k: {"uni": int(k.split("_")[1]), "all": int(k.split("_")[1]), "pca": 2000, "ens": 2200}[k.split("_")[0]]
best = max(mean.values())
within = [k for k in mean if mean[k] >= best - 0.005]
chosen = sorted(within, key=lambda k: (n_genes(k), -mean[k]))[0]
print("best", max(mean, key=mean.get), round(best, 4), "| within 0.005:", within, "| chosen:", chosen)
fam, k, pen = chosen.split("_"); k, pen = int(k), float(pen[1:])
assert fam == "all", "this script implements the variance-ranked family chosen on Dec 4"

DATA, _, GENES, RAWVAR = load_all(include_cllmap=True)
names = list(DATA)
rank = pd.concat([RAWVAR[n].rank(ascending=False) for n in names], axis=1).mean(1)
idx = np.argsort(rank.values, kind="stable")[:k]
Z = np.vstack([DATA[n][0].values for n in names])
T = np.concatenate([DATA[n][1].time_years.values for n in names])
E = np.concatenate([DATA[n][1].event.values for n in names])
S = np.concatenate([[i] * len(DATA[n][1]) for i, n in enumerate(names)])
b = ridge_cox_strat(Z[:, idx], T, E, S, pen)
genes = [GENES[i] for i in idx]
w = pd.DataFrame({"gene": genes, "weight": b}).sort_values("weight", key=np.abs, ascending=False)
out = step_dir("14_lock_model3")
w.to_csv(out / "model3_weights_regenerated.csv", index=False)
apparent = {n: cindex(DATA[n][1].time_years.values, DATA[n][1].event.values, DATA[n][0][genes].values @ b) for n in names}

L = pd.read_csv(MODELS / "model3_locked" / "model3_locked_weights.csv").set_index("gene").weight
dmax = float(np.abs(L.loc[w.gene].values - w.weight.values).max())
assert set(L.index) == set(w.gene) and dmax < 1e-8, f"Model 3 not reproduced (max diff {dmax})"
write_json("14_lock_model3", "lock_check.json", {
    "chosen": chosen, "mean_plain_loco_C": mean[chosen], "within_0.005": within, "n_genes": len(genes),
    "max_abs_weight_diff_vs_locked": dmax, "apparent_C_training_not_for_reporting": apparent,
    "locked_weights_sha256": sha256(MODELS / "model3_locked" / "model3_locked_weights.csv")})
print(f"Model 3 lock reproduced (max |diff| {dmax:.1e}).")
print(w.head(15).to_string(index=False))
