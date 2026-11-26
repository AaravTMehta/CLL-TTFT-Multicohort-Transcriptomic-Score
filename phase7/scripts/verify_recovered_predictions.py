"""Verify recovered E05_heldout_predictions.csv against the Phase 4 freeze (no refitting).
Writes an aggregate-only report to quality_control/recovered_predictions_verification.json."""
import hashlib, json
from pathlib import Path
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
import data
from style import ROOT

p = data.PRIVATE / "E05_heldout_predictions.csv"
rep = {"file_sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
df = data.dfci_predictions()                      # asserts n=98, 44 events, 3 C-indices vs freeze
rep["n"], rep["events"] = len(df), int(df.event.sum())
rep["cindex"] = {m: data.harrell(df.time.values.astype(float), df.event.values.astype(int), df[m].values) for m in data.MODELS}

# 1. cohort identity: same patients, times and events as the locked DFCI selection
part = pd.read_csv(data.PRIVATE / "participants.5m5qqp.tsv", sep="\t").set_index("participant_id")
ex = {"CRC-0007", "CRC-0011", "CRC-0028", "CRC-0033", "DFCI-5053", "JB-0010", "GCLL-0136"}
a = part.loc[~part.index.isin(ex) & (part.tumor_type == "CLL") & (part.treatment_status_at_samp == "Untreated")
             & ~part.cohort.isin(["UCSD", "GCLLSG"]) & (part.set_clinical_expression_clusters == "Yes")
             & ((part.set_clinical_genomic_treatment_naive_mcll == "Yes") | (part.set_clinical_genomic_treatment_naive_ucll == "Yes"))].sort_index()
te = a[(a.cohort == "DFCI") & (a.ffs_days > 0)]
assert list(te.index) == list(df.index), "participant order/identity differs"
assert np.allclose(te.ffs_days.values, df.time.values) and (te.ffs.values == df.event.values).all()
assert not set(df.index) & set(a[a.cohort == "ICGC"].index)
rep["cohort_identity"] = "98/98 participants, times and FFS events identical to locked DFCI selection; disjoint from ICGC"

# 2. clinical column recomputed from age + IGHV with archived ICGC artifacts
art = data.jload("E05_model_artifacts.json")
X = np.c_[te.age_at_reference_sample.astype(float), (te.IGHV_mut == "unmutated").astype(float)]
clin = ((X - np.array(art["clinical"]["mean"])) / np.array(art["clinical"]["scale"])) @ np.array(art["clinical"]["coef"])
rep["clinical_recomputed_max_abs_diff"] = float(np.max(np.abs(clin - df.clinical.values)))
assert rep["clinical_recomputed_max_abs_diff"] < 1e-12

# 3. risk groups, HR, log-rank vs verification.json
thr = art["combined"]["threshold"]; hi = df.combined.values >= thr
assert hi.sum() == data.jload("E05_results.json")["models"]["combined"]["high"] == 52
t, e = df.time.values.astype(float), df.event.values.astype(int)
lr = logrank_test(t[hi], t[~hi], e[hi], e[~hi])
cph = CoxPHFitter().fit(pd.DataFrame({"t": t, "e": e, "g": hi.astype(int)}), "t", "e")
hr, ci = float(cph.hazard_ratios_["g"]), np.exp(cph.confidence_intervals_.values[0])
F = data.FREEZE
assert abs(hr - F["B_hr"]) < 1e-6 and np.allclose(ci, F["B_hr_ci"], atol=1e-6) and abs(lr.p_value - F["B_logrank_p"]) < 1e-11
rep["groups"] = {"threshold": thr, "high": int(hi.sum()), "low": int((~hi).sum()),
                 "events_high": int(e[hi].sum()), "events_low": int(e[~hi].sum())}
rep["hr"], rep["hr_ci"], rep["logrank_p"] = hr, list(ci), lr.p_value

# 4. replay archived E06 code (phase4/run.py km/evaluate) on recovered predictions
src = (data.P4 / "run.py").read_text().split("if __name__")[0]
src = src.replace("P=Path('/mnt/data')", f"P=Path({str(data.REPO)!r})")
ns = {}; exec(compile(src, "run.py", "exec"), ns)
e6 = data.jload("E06_results.json"); rep["e06_replay"] = {}
for m in data.MODELS:
    A = art[m]; times, base = np.array(A["baseline_times_days"]), np.array(A["baseline_cumulative_hazard"])
    r = df[m].values
    def ph(q, r=r):
        i = np.searchsorted(times, q, side="right") - 1; h = base[i] if i >= 0 else 0
        return 1 - np.exp(-h * np.exp(r))
    ev = ns["evaluate"](t, e, r, ph, None)
    for yr in ("1", "3"):
        for k in ("auc", "brier", "predicted", "observed"):
            assert abs(ev[yr][k] - e6[m][yr][k]) < 1e-10, (m, yr, k)
    assert abs(ev["integrated_brier"] - e6[m]["integrated_brier"]) < 1e-10
    rep["e06_replay"][m] = {"auc_1y": ev["1"]["auc"], "auc_3y": ev["3"]["auc"], "brier_3y": ev["3"]["brier"],
                            "mean_pred_3y": ev["3"]["predicted"], "ibs": ev["integrated_brier"]}

# 5. paired bootstrap replay with archived seed
bs = ns["bootstrap"](t, e, {m: {"test": df[m].values} for m in data.MODELS})
r5 = data.jload("E05_results.json")["bootstrap"]
for m in data.MODELS:
    assert np.allclose(bs["ci"][m], r5["ci"][m], atol=1e-12)
for k, d in bs["differences"].items():
    assert abs(d["delta"] - r5["differences"][k]["delta"]) < 1e-12 and np.allclose(d["ci"], r5["differences"][k]["ci"], atol=1e-12)
rep["bootstrap_replay"] = f"{bs['valid']} resamples (seed 20261126): all CIs and paired differences identical to E05_results.json"
rep["status"] = "PASS"
(ROOT / "quality_control/recovered_predictions_verification.json").write_text(json.dumps(rep, indent=1, default=float))
print(json.dumps(rep, indent=1, default=float))
