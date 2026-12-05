"""Step 09 — Cohort characteristics (manuscript Table 1). Descriptive only.

Per time-to-first-treatment cohort: platform, sample type, centre, time origin, n, treatment events, median TTFT
(Kaplan-Meier, with 95% CI), median follow-up (reverse Kaplan-Meier), and, where recorded, age, sex, IGHV status and
genomic lesions. GEO microarray cohorts carry no IGHV, age or sex. Also listed: the IGHV-labelled cohorts used in
step 06 (no outcome data).
"""
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.utils import median_survival_times
from cllttft.paths import step_dir, write_json
from cllttft.inputs import require
from cllttft.microarray import load_cohort
from cllttft.geo import read_series_matrix
from cllttft import cllmap

require("gse39671_survival_aligned.csv", "gse22762_survival_aligned.csv", "participants.kpqxtc.tsv",
        "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "GSE22762-GPL96_series_matrix.txt.gz")
OUT = step_dir("09_cohort_characteristics")


def km(t, e):
    k = KaplanMeierFitter().fit(t, e)
    ci = median_survival_times(k.confidence_interval_)
    rk = KaplanMeierFitter().fit(t, 1 - np.asarray(e))          # reverse KM -> follow-up
    f = lambda v: None if not np.isfinite(v) else round(float(v), 2)
    return f(k.median_survival_time_), [f(ci.iloc[0, 0]), f(ci.iloc[0, 1])], f(rk.median_survival_time_)


rows = []
def add(name, platform, sample, centre, t, e, extra=None):
    med, ci, fu = km(t, e)
    r = {"cohort": name, "platform": platform, "sample": sample, "centre": centre, "time_origin": "sample date",
         "n": int(len(t)), "events": int(np.sum(e)), "events_pct": round(100 * float(np.mean(e)), 1),
         "median_ttft_years": med, "median_ttft_95ci": ci, "median_followup_years": fu}
    r.update(extra or {}); rows.append(r)


_, y = load_cohort("gse39671")
add("GSE39671", "Affymetrix U133 Plus 2.0", "blood leukemia cells, >90% CD5+CD19+", "UCSD (MILE study)", y.time_years, y.event,
    {"role": "development (Models 1-2); training/held-out (Models 3-4)"})
_, y = load_cohort("gse22762")
add("GSE22762 (GPL570)", "Affymetrix U133 Plus 2.0", "PBMC", "Munich (Herold et al.)", y.time_years, y.event,
    {"role": "external (Model 1); training/held-out (Models 3-4)"})
_, S = read_series_matrix("GSE22762-GPL96_series_matrix.txt.gz")
S = S[S["time to treatment (days)"].ne("NA")]
add("GSE22762 (U133A+B)", "Affymetrix U133A + U133B", "PBMC", "Munich (Herold et al.)",
    S["time to treatment (days)"].astype(float) / 365.25, S["treatment status (censoring day)"].astype(int),
    {"role": "external (WP2a); untouched for Models 3-4"})
c = cllmap.cohort()
for k in ("ICGC", "DFCI"):
    d = c[c.cohort == k]
    gen = {g: round(100 * float(d[g].mean()), 1) for g in ("TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut")}
    add(f"CLL-map {k}", "RNA-seq (TPM)", "CLL cells (CLL-map)", "ICGC Spain" if k == "ICGC" else "Dana-Farber", d.time_years, d.event,
        {"role": "external (Models 1-2); training/held-out (Models 3-4)", "age_median": float(d.age.median()),
         "age_iqr": [float(d.age.quantile(.25)), float(d.age.quantile(.75))], "male_pct": round(100 * float(d.male.mean()), 1),
         "IGHV_unmutated_pct": round(100 * float(d.U_CLL.mean()), 1), "IGHV_known": int(d.U_CLL.notna().sum()),
         "genomic_lesion_pct": gen})
tab = pd.DataFrame(rows)
tab.to_csv(OUT / "table1_cohorts.csv", index=False)
ighv = [{"cohort": "GSE28654", "platform": "U133 Plus 2.0", "sample": "CD19+ purified", "n_with_IGHV": 89},
        {"cohort": "GSE51529", "platform": "HuGene 1.0 ST", "sample": "CLL cells", "n_with_IGHV": 216},
        {"cohort": "GSE9992", "platform": "U133A", "sample": "CLL cells", "n_with_IGHV": 60}]
write_json("09_cohort_characteristics", "cohort_characteristics.json", {"ttft_cohorts": rows, "ighv_cohorts_step06": ighv})
print(tab[["cohort", "n", "events", "events_pct", "median_ttft_years", "median_followup_years"]].to_string(index=False))
