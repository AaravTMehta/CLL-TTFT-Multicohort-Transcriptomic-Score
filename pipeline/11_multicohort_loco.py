"""Step 11 — Multicohort expression model for TTFT, honest performance by nested leave-one-cohort-out (LOCO).

Training data = every cohort except the held-out one, pooled (genes z-scored within cohort; Cox strata =
cohort). Candidate configurations are fixed below BEFORE any run. For each held-out cohort:
  inner step: LOCO among the training cohorts picks the configuration with the best mean inner C
              (ties within 0.005 -> fewer genes);
  outer step: refit that configuration on all training cohorts and score the held-out cohort once.
The held-out cohort's outcomes never influence gene choice, weights or configuration.
Also reported (transparency, NOT the headline): every configuration's plain outer-LOCO C.

Usage: python pipeline/11_multicohort_loco.py [--microarray-only]
"""
import json, time, argparse
import numpy as np
import pandas as pd
from cllttft.paths import step_dir, write_json
from cllttft.inputs import require
from cllttft.harmonize import load_all
from cllttft.loco import MultiCohort, CONFIGS, name

ap = argparse.ArgumentParser(); ap.add_argument("--microarray-only", action="store_true"); a = ap.parse_args()
require("gse39671_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv", "gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv")
if not a.microarray_only:
    require("participants.kpqxtc.tsv", "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
DATA, clin, GENES, RAWVAR = load_all(include_cllmap=not a.microarray_only)
COHORTS = list(DATA)
OUT = step_dir("11_multicohort_loco" + ("_microarray_only" if a.microarray_only else ""))
print("cohorts:", {k: (v[0].shape[0], int(v[1].event.sum())) for k, v in DATA.items()}, "common genes:", len(GENES))

MC = MultiCohort(DATA, RAWVAR)
t0 = time.time()
plain = {name(c): MC.loco_scores(c) for c in CONFIGS}
print(f"plain LOCO done ({time.time() - t0:.0f}s)")
nested = {}
for h in COHORTS:
    if len(COHORTS) < 3:
        continue  # nested selection needs >= 2 training cohorts (microarray-only dry run)
    nested[h], risk = MC.nested(h)
    risk.to_csv(OUT / f"heldout_risk_{h}.csv")
    print(f"held-out {h:14s} chose {nested[h]['chosen']:14s} C {nested[h]['C']:.3f} ({nested[h]['ci'][0]:.3f}-{nested[h]['ci'][1]:.3f})")

tbl = pd.DataFrame(plain).T; tbl["mean"] = tbl.mean(1)
print(tbl.round(3).sort_values("mean", ascending=False).to_string())
write_json(OUT.name, "multicohort_loco.json",
           {"cohorts": {k: [int(v[0].shape[0]), int(v[1].event.sum())] for k, v in DATA.items()}, "common_genes": len(GENES),
            "configs": [name(c) for c in CONFIGS], "nested_loco": nested, "plain_loco": plain})
print(f"runtime {time.time() - t0:.0f}s")
