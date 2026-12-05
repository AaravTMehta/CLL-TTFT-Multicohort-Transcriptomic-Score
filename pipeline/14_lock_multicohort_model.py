"""Step 14 — Lock the final multicohort model. NOT pre-registered.
  --variant full              -> Model 3 (locked Dec 4, 2026; models/model3_locked)
  --variant composition_free  -> Model 4 (main model from Dec 4, 2026; models/model4_locked)

Selection rule (the inner rule of step 11 applied to all four cohorts): highest mean plain-LOCO C across the four
cohorts; any configuration within 0.005 of the best with fewer genes wins; remaining ties -> higher mean C (step 11's
inner rule breaks remaining ties by list order instead; this cannot change the chosen Model 3 or Model 4).
Final fit: all four cohorts pooled (535 patients, 280 events), genes z-scored within cohort, strata = cohort.
Every configuration is linear in the z-scored genes, so the lock is a gene -> weight table.

If the model folder does not exist yet, this step creates the lock (weights, meta, SHA256SUMS). Otherwise it
regenerates the weights into results/14_lock_multicohort_model<_variant>/ and asserts they equal the locked ones.
Honest performance is the nested estimate from step 11, not the apparent C stored here.
"""
import hashlib
import json
import numpy as np
import pandas as pd
from cllttft.paths import RESULTS, MODELS, step_dir, write_json
from cllttft.inputs import sha256
from cllttft.harmonize import load_variant
from cllttft.loco import MultiCohort, CONFIGS, name, n_genes
from cllttft.cox import ridge_cox_strat
from cllttft.metrics import cindex
from cllttft import cli

A = cli.parse()
MODEL_DIR = {"full": "model3_locked", "composition_free": "model4_locked"}[A.variant]
LABEL = {"full": "Model 3", "composition_free": "Model 4"}[A.variant]
o2 = json.loads((RESULTS / ("11_multicohort_loco" + A.sfx) / "multicohort_loco.json").read_text())
mean = {k: float(np.mean(list(v.values()))) for k, v in o2["plain_loco"].items()}
cfg_of = {name(c): c for c in CONFIGS}
best = max(mean.values())
within = [k for k in mean if mean[k] >= best - 0.005]
chosen = sorted(within, key=lambda k: (n_genes(cfg_of[k]), -mean[k]))[0]
print(LABEL, "| best", max(mean, key=mean.get), round(best, 4), "| within 0.005:", within, "| chosen:", chosen)
cfg = cfg_of[chosen]

DATA, _, GENES, RAWVAR = load_variant(A.variant, include_cllmap=True)
MC = MultiCohort(DATA, RAWVAR)
names = MC.cohorts
if cfg[0] == "all":   # original Model 3 code path (kept so the Model 3 lock regenerates bit-for-bit)
    Z, T, E, S = MC.stack(names)
    idx = MC.var_rank(names)[:cfg[1]]
    b = ridge_cox_strat(Z[:, idx], T, E, S, cfg[2])
    genes, weights = [GENES[i] for i in idx], b
else:                 # any other configuration: read the linear weights off the fitted scorer
    f = MC.fit(cfg, names)
    full_w = f(np.eye(len(GENES))) - f(np.zeros((1, len(GENES))))[0]
    nz = np.abs(full_w) > 0
    genes, weights = [g for g, k in zip(GENES, nz) if k], full_w[nz]
w = pd.DataFrame({"gene": genes, "weight": weights}).sort_values("weight", key=np.abs, ascending=False)
out = step_dir("14_lock_multicohort_model" + A.sfx)
w.to_csv(out / "weights_regenerated.csv", index=False)
apparent = {n: cindex(DATA[n][1].time_years.values, DATA[n][1].event.values, DATA[n][0][genes].values @ w.set_index("gene").loc[genes, "weight"].values)
            for n in names}

lock_dir = MODELS / MODEL_DIR
wfile = lock_dir / f"{MODEL_DIR.replace('_locked', '')}_locked_weights.csv"
if not wfile.exists():
    lock_dir.mkdir(parents=True)
    w.to_csv(wfile, index=False)
    meta = {"model": LABEL, "variant": A.variant, "config": chosen, "selection_rule": "max mean plain-LOCO C; within 0.005 fewer genes wins",
            "mean_plain_loco_C": mean[chosen], "training_cohorts": o2["cohorts"], "n_genes": len(genes), "strata": "cohort",
            "genes_excluded_by_variant": "results/15_cell_composition/genes_dropped.csv" if A.variant != "full" else None,
            "scoring": "z-score each gene within the new cohort, risk = sum(weight * z)",
            "apparent_C_training_not_for_reporting": apparent,
            "honest_estimate": f"results/11_multicohort_loco{A.sfx}/multicohort_loco.json (nested_loco)"}
    mfile = lock_dir / f"{MODEL_DIR.replace('_locked', '')}_locked_meta.json"
    mfile.write_text(json.dumps(meta, indent=2) + "\n")
    (lock_dir / "SHA256SUMS").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in (wfile, mfile)))
    print(f"CREATED lock {lock_dir}")
L = pd.read_csv(wfile).set_index("gene").weight
dmax = float(np.abs(L.loc[w.gene].values - w.weight.values).max())
assert set(L.index) == set(w.gene) and dmax < 1e-8, f"{LABEL} not reproduced (max diff {dmax})"
write_json(out.name, "lock_check.json", {
    "chosen": chosen, "mean_plain_loco_C": mean[chosen], "within_0.005": within, "n_genes": len(genes),
    "max_abs_weight_diff_vs_locked": dmax, "apparent_C_training_not_for_reporting": apparent,
    "locked_weights_sha256": sha256(wfile)})
print(f"{LABEL} lock reproduced (max |diff| {dmax:.1e}).")
print(w.head(15).to_string(index=False))
