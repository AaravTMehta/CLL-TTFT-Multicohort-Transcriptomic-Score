"""Sanity gate (Dec 3, 2026): re-score GSE22762 GPL570 (n = 70) with the locked Model 1 and confirm the
locked external C-index (0.7198, June 3, 2026). Required before any rebuilt analysis is trusted."""
import json
from datetime import datetime

from common import DATA, REPO, cindex, load_cohort, model1, save_json, score, sha256

X, y = load_cohort("gse22762")
m1 = model1()
s_dev, n_dev = score(X, m1, mode="dev")
s_win, _ = score(X, m1, mode="within")
locked = json.loads((REPO / "model/locked/compact_gse22762_external_validation_metrics_locked.json").read_text())["external_cindex"]
c_dev = cindex(y.time_years, y.event, s_dev)
out = {
    "run": datetime.now().isoformat(timespec="seconds"),
    "n": int(len(y)), "events": int(y.event.sum()), "model1_genes_measured": n_dev,
    "C_dev_scaler": c_dev, "C_locked_june": locked, "abs_diff": abs(c_dev - locked),
    "C_within_cohort_z": cindex(y.time_years, y.event, s_win),
    "PASS": bool(abs(c_dev - locked) < 1e-9),
    "input_sha256_12": {f: sha256(DATA / f) for f in ["gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv"]},
}
print(json.dumps(out, indent=2))
save_json(out, "wp00_reproduce_locked.json")
assert out["PASS"], "Locked C-index NOT reproduced - stop."
