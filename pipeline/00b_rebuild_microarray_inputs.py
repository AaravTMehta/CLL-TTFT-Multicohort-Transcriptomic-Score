"""Step 00b — Rebuild the two processed GPL570 microarray inputs from raw GEO files and verify them.

The analyses read gse39671_* and gse22762_* files produced in June 2026 by legacy/june2026_pipeline (Colab).
This step regenerates them from the public GEO series matrices with src/cllttft/geo.py (same rule as the legacy
script 02: first annotated gene symbol per probe, median over probes) and checks that
  - expression matches the processed files for every patient and gene (max |difference| <= 1e-5, i.e. rounding);
  - time to treatment and event match exactly (time to 1e-6 years).
GSE39671: time = "sampling time to first treatment (years)", event = "treatment event (1: yes, 0: no)".
GSE22762 (GPL570): time = max("time to treatment (days)", 1) / 365.25 (one patient treated on day 0 was set to day 1
by the June pipeline, which required positive times); event = "treatment status". Checked for the processed file's
70 patients (the other 37 GPL570 samples have no time to treatment in GEO).
"""
import numpy as np
import pandas as pd
from cllttft.paths import write_json
from cllttft.inputs import require
from cllttft.geo import gene_matrix
from cllttft.microarray import load_cohort

require("GSE39671_series_matrix.txt.gz", "GSE22762-GPL570_series_matrix.txt.gz", "GPL570.annot.gz",
        "gse39671_X_gene_aligned.tsv.gz", "gse39671_survival_aligned.csv",
        "gse22762_X_gene_aligned.tsv.gz", "gse22762_survival_aligned.csv")
out = {}
for name, series in (("gse39671", "GSE39671_series_matrix.txt.gz"), ("gse22762", "GSE22762-GPL570_series_matrix.txt.gz")):
    Xg, S = gene_matrix(series, "GPL570.annot.gz")
    X, y = load_cohort(name)
    genes = [g for g in X.columns if g in Xg.columns]
    pts = [p for p in X.index if p in Xg.index]
    diff = float(np.abs(Xg.loc[pts, genes].values - X.loc[pts, genes].values).max())
    if name == "gse39671":
        t = S["sampling time to first treatment (years)"].astype(float)
        e = S["treatment event (1"].str.extract(r"(\d)\s*$")[0].astype(int)
    else:
        t = pd.to_numeric(S["time to treatment (days)"], errors="coerce").clip(lower=1) / 365.25
        e = pd.to_numeric(S["treatment status (censoring day)"], errors="coerce")
    dt = float(np.abs(t.loc[y.index].values - y.time_years.values).max())
    de = int((e.loc[y.index].values != y.event.values).sum())
    out[name] = {"patients_processed": int(len(X)), "patients_found_in_geo": len(pts), "genes_processed": int(X.shape[1]),
                 "genes_found_in_rebuild": len(genes), "max_abs_expression_diff": diff, "max_abs_time_diff_years": dt,
                 "event_mismatches": de}
    ok = len(pts) == len(X) and len(genes) == X.shape[1] and diff <= 1e-5 and dt <= 1e-6 and de == 0
    out[name]["PASS"] = bool(ok)
    print(name, out[name])
write_json("00b_rebuild_microarray_inputs", "rebuild_check.json", out)
assert all(v["PASS"] for v in out.values()), "processed microarray inputs NOT reproduced from GEO"
