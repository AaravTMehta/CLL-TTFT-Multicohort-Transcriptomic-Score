"""Sensitivity check: do the 3 CLL-map patients with zero recorded follow-up change the held-out C-index?
Run from the repo root after step 13 has been run:  python tools/check_zero_followup.py
Result (Dec 9, 2026): ICGC C 0.7134 with and without them; DFCI C 0.792 with and without them.
"""
import pandas as pd
from lifelines.utils import concordance_index
src = open("pipeline/13_robustness.py").read()
g = {}
exec(compile(src[:src.index("# within-IGHV KM")], "pipeline/13_robustness.py", "exec"), g)
c = g["c"]
for h in ["CLLMAP_ICGC", "CLLMAP_DFCI"]:
    r = pd.read_csv(f"results/11_multicohort_loco_composition_free/heldout_risk_{h}.csv", index_col=0).risk
    d = c.loc[c.index.intersection(r.index)].copy()
    d["risk"] = r.loc[d.index]
    full = concordance_index(d.time_years, -d.risk, d.event)
    nz = d[d.time_years > 0]
    sub = concordance_index(nz.time_years, -nz.risk, nz.event)
    print(f"{h}: n {len(d)} C {full:.4f} | without zero-time patients: n {len(nz)} C {sub:.4f}")
