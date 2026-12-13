"""Step 27 — GSE22762: discrimination in patients untreated at sampling (post hoc, Dec 13, 2026).

Source of treatment status: patient-level table sent by Prof. Tobias Herold (LMU Munich) on Dec 12, 2026
("further_information_GSE22762 .xlsx"; SHA-256 de64746f...). It is NOT public and is NOT stored in this repository:
place it outside the repo and point CLL_PRIVATE to that folder (file name herold_gse22762_treatment_status.xlsx).
Only aggregate results (counts, C-indices) are written here; no per-patient file is written.

Columns used (by position): 1 anonymised ID (GEDxxx), 2 line of therapy, 3 initial diagnosis (1/0),
4 treatment before array (1 = yes, 0 = no, blank = not known). IDs are matched to GEO through the GEDxxx code in
each sample title (no row-order assumption).

Definitions
  naive          treatment before array = 0
  naive_strict   naive, excluding patients whose line of therapy is 2 or higher (meaning of that column not yet
                 confirmed by the source) and the patient whose line-of-therapy entry is free text
  no_known_prior every patient except treatment before array = 1 (naive + unknown)
  pretreated     treatment before array = 1 (descriptive only)

Scores (all fixed before this step; nothing is refitted or reselected):
  GPL570 (70 patients, 35 events): Model 1 and Model 2 locked, development scaling (original Model 1 rule;
    both trained on GSE39671 only, so GSE22762 is external for them); Model 4 held-out leave-one-cohort-out score
    of the locked specification trained without GSE22762 (results/19_model4_checks).
  U133A/B (31 patients, 21 events): Models 1, 2 and 4 locked, within-cohort z-scoring (step 08 rule, which this
    step reproduces exactly), and the locked specification refitted without any GSE22762 outcome (step 25 F).
  Scores are computed once on the full analysed set; subsets only drop patients, so no score changes.

Per subset: n, events, Harrell's C (lifelines), 95% percentile CI from 5,000 bootstrap resamples, and a
size-matched null: C in 5,000 random subsets of the same size drawn from the full set, to separate the effect
of a smaller sample from the effect of which patients were removed. Pooled over both platforms: C over pairs
within the same platform. Score by status group: Mann-Whitney test, naive vs pretreated.
"""
import os
import hashlib
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from lifelines.utils import concordance_index
from cllttft.paths import RESULTS, write_json
from cllttft.inputs import require
from cllttft.geo import read_series_matrix, probe_to_gene, gene_matrix
from cllttft.models import model1, model2, model4, score

warnings.filterwarnings("ignore")
STEP, SEED, B = "27_gse22762_treatment_status", 20261213, 5000
HEROLD_SHA = "de64746fd6bf3bf8d462d71ea77a1b9b118d0b60bac564ba912806548cc40886"
require("GSE22762-GPL570_series_matrix.txt.gz", "GSE22762-GPL96_series_matrix.txt.gz",
        "GSE22762-GPL97_series_matrix.txt.gz", "GPL570.annot.gz", "GPL96.annot.gz", "GPL97.annot.gz")


def C(t, e, r):
    return float(concordance_index(np.asarray(t, float), -np.asarray(r, float), np.asarray(e)))


def C_pooled(t, e, r, g):
    """Harrell's C over comparable pairs within the same group (platform)."""
    num = den = 0.0
    for s in np.unique(g):
        m = g == s
        tt, ee, rr = t[m], e[m], r[m]
        for i in np.where(ee == 1)[0]:
            j = tt > tt[i]
            den += j.sum()
            num += (rr[j] < rr[i]).sum() + 0.5 * (rr[j] == rr[i]).sum()
    return float(num / den)


# ---------------- private treatment-status table
priv = Path(os.environ.get("CLL_PRIVATE", "")) / "herold_gse22762_treatment_status.xlsx"
assert priv.exists(), "set CLL_PRIVATE to the folder holding herold_gse22762_treatment_status.xlsx (not public)"
assert hashlib.sha256(priv.read_bytes()).hexdigest() == HEROLD_SHA, "treatment-status file differs from Dec 12 copy"
H = pd.read_excel(priv, header=0)
H.columns = ["ged", "line", "initdx", "tba"] + list(H.columns[4:])
H["ged"] = H["ged"].astype(str).str.strip()
assert H.ged.is_unique and len(H) == 156
line_num = pd.to_numeric(H["line"], errors="coerce")
H["free_text_line"] = H["line"].notna() & line_num.isna()
H["tba"] = pd.to_numeric(H["tba"], errors="coerce")
H["status"] = H["tba"].map({0: "naive", 1: "pretreated"}).fillna("unknown")
H["conflict"] = (H.status == "naive") & (line_num >= 2)
H = H.set_index("ged")

# ---------------- GPL570: 70 patients
Xg, S = gene_matrix("GSE22762-GPL570_series_matrix.txt.gz", "GPL570.annot.gz")
t = pd.to_numeric(S["time to treatment (days)"], errors="coerce").clip(lower=1) / 365.25
e = pd.to_numeric(S["treatment status (censoring day)"], errors="coerce")
keep = t.notna() & e.isin([0, 1])
g570 = pd.DataFrame({"time": t[keep], "event": e[keep].astype(int),
                     "ged": S.loc[keep, "title"].str.extract(r"(GED\d+)")[0]})
assert len(g570) == 70 and g570.event.sum() == 35
X570 = Xg.loc[g570.index]
g570["model1"] = score(X570, model1(), mode="dev")[0]
g570["model2"] = score(X570, model2(), mode="dev")[0]
lo = pd.read_csv(RESULTS / "19_model4_checks" / "heldout_risk_locked_spec_GSE22762.csv", index_col=0)["risk"]
g570["model4"] = lo.loc[g570.index]
g570["platform"] = "GPL570"

# ---------------- U133A/B: 31 patients (step 08 rule)
XA, SA = read_series_matrix("GSE22762-GPL96_series_matrix.txt.gz")
XB, SB = read_series_matrix("GSE22762-GPL97_series_matrix.txt.gz")
pidA, pidB = SA.title.str.extract(r"(GED\d+)")[0], SB.title.str.extract(r"(GED\d+)")[0]
XA.columns, XB.columns = pidA.loc[XA.columns].values, pidB.loc[XB.columns].values
parts = []
for Xp, ann in ((XA, "GPL96.annot.gz"), (XB, "GPL97.annot.gz")):
    m = probe_to_gene(ann, all_symbols=True); m = m[m.index.isin(Xp.index)]
    parts.append(Xp.loc[m.index, pidA.values].set_axis(m.values, axis=0))
Xab = pd.concat(parts).groupby(level=0).median().T
SAi = SA.set_axis(pd.Index(list(pd.Series(pidA.values, index=SA.index).loc[SA.index])), axis=0)
k = SAi.index[SAi["time to treatment (days)"].ne("NA") & SAi["treatment status (censoring day)"].isin(["0", "1"])]
Xab = Xab.loc[k]
gab = pd.DataFrame({"time": SAi.loc[k, "time to treatment (days)"].astype(float).values / 365.25,
                    "event": SAi.loc[k, "treatment status (censoring day)"].astype(int).values, "ged": k}, index=k)
assert len(gab) == 31 and gab.event.sum() == 21
w_no22762 = pd.read_csv(RESULTS / "25_gse22762_time_origin" / "weights_locked_spec_no_gse22762.csv").set_index("gene")[["weight"]]
for nm, mdl in (("model1", model1()), ("model2", model2()), ("model4", model4()), ("model4_no_gse22762", w_no22762)):
    gab[nm] = score(Xab, mdl, mode="within")[0]
gab["platform"] = "U133AB"
# reproduce recorded step 08 / step 25 values before going further
for nm, ref in (("model1", 0.686), ("model2", 0.715), ("model4", 0.645), ("model4_no_gse22762", 0.590)):
    assert abs(C(gab.time, gab.event, gab[nm]) - ref) < 0.0015, (nm, C(gab.time, gab.event, gab[nm]))

# ---------------- attach treatment status
for d in (g570, gab):
    assert d.ged.isin(H.index).all()
    for c in ("status", "conflict", "free_text_line"):
        d[c] = H.loc[d.ged, c].values
assert not set(g570.ged) & set(gab.ged)

SUBSETS = {"all": lambda d: np.ones(len(d), bool),
           "naive": lambda d: (d.status == "naive").values,
           "naive_strict": lambda d: ((d.status == "naive") & ~d.conflict & ~d.free_text_line).values,
           "no_known_prior": lambda d: (d.status != "pretreated").values}
rng = np.random.default_rng(SEED)
out = {"source": "Herold, personal communication Dec 12, 2026 (table not public)", "seed": SEED, "bootstraps": B}


def describe(d):
    r = {}
    for s in ("naive", "pretreated", "unknown"):
        m = d.status == s
        r[s] = {"n": int(m.sum()), "events": int(d.event[m].sum()),
                "median_time_years_events": float(d.time[m & (d.event == 1)].median()) if (m & (d.event == 1)).any() else None}
    r["naive_with_line_ge2"] = int(d.conflict.sum())
    r["free_text_line"] = int(d.free_text_line.sum())
    r["free_text_line_status"] = d.status[d.free_text_line].tolist()
    return r


def evaluate(d, models):
    T, E = d.time.values, d.event.values
    res = {}
    for sname, f in SUBSETS.items():
        m = f(d); n = int(m.sum())
        res[sname] = {"n": n, "events": int(E[m].sum())}
        boot = [rng.integers(0, n, n) for _ in range(B)]
        null = [rng.choice(len(d), n, replace=False) for _ in range(B)] if n < len(d) else None
        for mdl in models:
            r = d[mdl].values
            c = C(T[m], E[m], r[m])
            bs = np.array([C(T[m][i], E[m][i], r[m][i]) for i in boot])
            row = {"C": c, "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]}
            if null is not None:
                nl = np.array([C(T[i], E[i], r[i]) for i in null])
                row["random_same_size_C_median"] = float(np.median(nl))
                row["random_same_size_C_95range"] = [float(np.percentile(nl, 2.5)), float(np.percentile(nl, 97.5))]
                row["percentile_vs_random"] = float((nl < c).mean() * 100)
            res[sname][mdl] = row
    sc = {}
    for mdl in models:
        a, b = d.loc[d.status == "naive", mdl], d.loc[d.status == "pretreated", mdl]
        sc[mdl] = {"median_naive": float(a.median()), "median_pretreated": float(b.median()),
                   "mannwhitney_p": float(mannwhitneyu(a, b).pvalue)}
    res["score_by_status"] = sc
    return res


M570 = ["model1", "model2", "model4"]
MAB = ["model1", "model2", "model4", "model4_no_gse22762"]
out["GPL570"] = {"counts": describe(g570), "results": evaluate(g570, M570),
                 "scores": "Model 1/2 locked (development scaling, external); Model 4 = held-out LOCO score (trained without GSE22762)"}
out["U133AB"] = {"counts": describe(gab), "results": evaluate(gab, MAB),
                 "scores": "locked weights, within-cohort z-scoring (step 08); model4_no_gse22762 = step 25 F refit"}

# pooled over both platforms (pairs within platform); Model 4 uses only scores that never saw that patient's outcome
both = pd.concat([g570, gab.assign(model4_clean=gab["model4_no_gse22762"])])
both.loc[both.platform == "GPL570", "model4_clean"] = both.loc[both.platform == "GPL570", "model4"]
pooled = {}
for sname, f in SUBSETS.items():
    m = f(both)
    pooled[sname] = {"n": int(m.sum()), "events": int(both.event.values[m].sum())}
    for mdl in ("model1", "model2", "model4_clean"):
        T, E, R, G = (both[c].values[m] for c in ("time", "event", mdl, "platform"))
        bs = []
        for _ in range(B):
            i = np.concatenate([rng.choice(np.where(G == p)[0], (G == p).sum()) for p in np.unique(G)])
            bs.append(C_pooled(T[i], E[i], R[i], G[i]))
        pooled[sname][mdl] = {"C": C_pooled(T, E, R, G), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]}
out["pooled_both_platforms"] = pooled
out["pooled_note"] = "C over pairs within platform; bootstrap resamples within platform. model4_clean = held-out LOCO (GPL570) + refit without GSE22762 (U133A/B)."

write_json(STEP, "gse22762_treatment_status.json", out)
for p in ("GPL570", "U133AB"):
    print(p, out[p]["counts"])
    for s in SUBSETS:
        r = out[p]["results"][s]
        print(f"  {s:15s} n {r['n']:3d} ev {r['events']:3d}  " + "  ".join(
            f"{mm} {r[mm]['C']:.3f} ({r[mm]['ci'][0]:.2f}-{r[mm]['ci'][1]:.2f})" + (f" pct {r[mm]['percentile_vs_random']:.0f}" if 'percentile_vs_random' in r[mm] else "")
            for mm in (M570 if p == "GPL570" else MAB)))
    print("  score by status", {k: round(v["mannwhitney_p"], 3) for k, v in out[p]["results"]["score_by_status"].items()})
print("POOLED")
for s, r in pooled.items():
    print(f"  {s:15s} n {r['n']:3d} ev {r['events']:3d}  " + "  ".join(f"{mm} {r[mm]['C']:.3f} ({r[mm]['ci'][0]:.2f}-{r[mm]['ci'][1]:.2f})" for mm in ("model1", "model2", "model4_clean")))
