"""Step 01 — Sanity gate: re-score GSE22762 (GPL570, n = 70) with the locked Model 1 and confirm the locked
external C-index (0.7198, June 3, 2026). Every later step depends on this passing.
Origin: analyses/wp00_reproduce_locked.py (Dec 3, 2026)."""
import json
from cllttft.paths import MODELS, write_json
from cllttft.inputs import require
from cllttft.microarray import load_cohort
from cllttft.models import model1, score
from cllttft.metrics import cindex_lifelines

require("gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv")
X, y = load_cohort("gse22762")
m1 = model1()
s_dev, n_dev = score(X, m1, mode="dev")
s_win, _ = score(X, m1, mode="within")
locked = json.loads((MODELS / "model1_locked" / "compact_gse22762_external_validation_metrics_locked.json").read_text())["external_cindex"]
c_dev = cindex_lifelines(y.time_years, y.event, s_dev)
out = {"n": int(len(y)), "events": int(y.event.sum()), "model1_genes_measured": n_dev,
       "C_dev_scaler": c_dev, "C_locked_june": locked, "abs_diff": abs(c_dev - locked),
       "C_within_cohort_z": cindex_lifelines(y.time_years, y.event, s_win), "PASS": bool(abs(c_dev - locked) < 1e-9)}
print(json.dumps(out, indent=2))
write_json("01_reproduce_model1", "reproduce_model1.json", out)
assert out["PASS"], "Locked C-index NOT reproduced - stop."
