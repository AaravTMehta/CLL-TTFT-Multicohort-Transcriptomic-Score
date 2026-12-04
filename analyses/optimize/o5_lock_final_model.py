"""O5 — Lock the final multicohort model ("Model 3").

Selection rule (same as the inner rule in O2): highest mean plain-LOCO C across the 4 cohorts; any configuration
within 0.005 of the best with fewer genes wins; remaining ties -> higher mean C.
Final fit: all 4 cohorts pooled (genes z-scored within cohort, Cox strata = cohort).
Saves weights, gene list, config, and SHA-256 of the outputs. Scoring a new cohort: z-score each model gene within
that cohort (needs a batch of samples; a single-sample version is future work) and take the weighted sum.
"""
import hashlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.argv = [sys.argv[0]]
RES = HERE.parent / "results"
o2 = json.loads((RES / "o2_multicohort_loco.json").read_text())
mean = {k: float(np.mean(list(v.values()))) for k, v in o2["plain_loco"].items()}
ng = lambda k: {"uni": int(k.split("_")[1]), "all": int(k.split("_")[1]), "pca": 2000, "ens": 2200}[k.split("_")[0]]
best = max(mean.values())
cands = [k for k in mean if mean[k] >= best - 0.005]
chosen = sorted(cands, key=lambda k: (ng(k), -mean[k]))[0]
print("best", max(mean, key=mean.get), round(best, 4), "| within 0.005:", cands, "| chosen:", chosen, round(mean[chosen], 4))

# reuse O2's machinery
import importlib.util
spec = importlib.util.spec_from_file_location("o2", HERE / "o2_multicohort_loco.py")
src = (HERE / "o2_multicohort_loco.py").read_text().split("t0 = time.time()")[0]  # definitions only, no runs
ns = {"__file__": str(HERE / "o2_multicohort_loco.py"), "__name__": "o2defs"}
exec(compile(src, "o2_defs", "exec"), ns)
fam, k, pen = chosen.split("_"); cfg = (fam, int(k), float(pen[1:]))
assert fam in ("all", "uni")
names = ns["COHORTS"]; Z, T, E, S = ns["stack"](names)
if fam == "all":
    idx = ns["var_rank"](names)[:cfg[1]]
else:
    idx = np.argsort(-np.abs(ns["univariate_score"](Z, T, E, S)), kind="stable")[:cfg[1]]
b = ns["ridge_cox_strat"](Z[:, idx], T, E, S, cfg[2])
genes = [ns["GENES"][i] for i in idx]
w = pd.DataFrame({"gene": genes, "weight": b}).sort_values("weight", key=np.abs, ascending=False)
out = HERE.parent.parent / "model3"; out.mkdir(exist_ok=True)
w.to_csv(out / "model3_locked_weights.csv", index=False)
apparent = {n: ns["cidx"](ns["DATA"][n][1].time_years.values, ns["DATA"][n][1].event.values, ns["DATA"][n][0][genes].values @ b) for n in names}
meta = {"config": chosen, "selection_rule": "max mean plain-LOCO C; within 0.005 fewer genes wins", "mean_plain_loco_C": mean[chosen],
        "training_cohorts": o2["cohorts"], "n_genes": len(genes), "penalizer": cfg[2], "strata": "cohort",
        "scoring": "z-score each gene within the new cohort, risk = sum(weight * z)",
        "apparent_C_training_not_for_reporting": apparent,
        "honest_estimate": "see results/o2_multicohort_loco.json nested_loco"}
(out / "model3_locked_meta.json").write_text(json.dumps(meta, indent=2))
sums = "".join(f"{hashlib.sha256((out / f).read_bytes()).hexdigest()}  {f}\n" for f in ("model3_locked_weights.csv", "model3_locked_meta.json"))
(out / "SHA256SUMS").write_text(sums); print(sums); print(w.head(25).to_string(index=False))
