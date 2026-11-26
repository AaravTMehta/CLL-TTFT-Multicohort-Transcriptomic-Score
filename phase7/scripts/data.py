"""Source-data access and verification for Phase 7 figures.

Every value drawn in a figure is read from an archived file and checked
against the frozen Phase 4 / September results (FREEZE below). Nothing here
fits, tunes or re-optimises a model. Patient-level inputs are read from the
private research archive (CLL_PRIVATE, default ../private_inputs) and are
never written to the repository.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PHASE7 = HERE.parent
REPO = Path(os.environ.get("CLL_REPO", PHASE7.parent / "cll-ttft-transcriptomic-survival-model"))
if not (REPO / "phase4").exists():  # when phase7 lives inside the repository
    REPO = PHASE7.parent
PRIVATE = Path(os.environ.get("CLL_PRIVATE", "/home/claude/private_inputs"))
P4 = REPO / "phase4"

# Frozen values (SCIENTIFIC_FREEZE.md, FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json)
FREEZE = {
    "A_ext_c": 0.719790986, "A_ext_ci": (0.619713308, 0.814233311),
    "A_hr": 3.9491, "A_hr_ci": (1.6296, 9.5699), "A_logrank_p": 0.00104315,
    "A_high": 42, "A_low": 28,
    "A_nested_mean": 0.671791171, "A_nested_sd": 0.057549997,
    "A_folds": (0.701357466, 0.607287449, 0.689795918, 0.742489270, 0.618025751),
    "B_c": {"clinical": 0.705910543, "molecular": 0.723642173, "combined": 0.733226837},
    "B_ci": {"clinical": (0.626913061, 0.780784658), "molecular": (0.645251322, 0.798128684),
             "combined": (0.654626710, 0.808832945)},
    "B_delta": 0.027316294, "B_delta_ci": (-0.027580462, 0.087246057),
    "B_hr": 4.997232303, "B_hr_ci": (2.386154248, 10.465513999), "B_logrank_p": 2.486779e-6,
    "auc1": (0.776683, 0.716030, 0.733125), "auc3": (0.788254, 0.796933, 0.812073),
    "brier1": (0.100127, 0.104696, 0.096716), "brier3": (0.213773, 0.190682, 0.174291),
    "ibs": (0.139853, 0.133184, 0.124329),
    "pred3": 0.430242, "obs3": 0.301120,
    "sens": {"primary": 0.733227, "zero_day": 0.733227, "no_y": 0.732907, "sex_adj": 0.734185},
}
MODELS = ("clinical", "molecular", "combined")


def _close(a, b, tol, name):
    if isinstance(a, (tuple, list, np.ndarray)):
        for x, y in zip(a, b):
            _close(x, y, tol, name)
        return
    assert abs(float(a) - float(b)) <= tol, f"{name}: {a} != frozen {b}"


def jload(name):
    return json.loads((P4 / name).read_text())


# ------------------------------------------------------------------ Study A
def study_a_coefficients() -> pd.DataFrame:
    """Frozen September 30-gene Ridge Cox coefficients (GSE39671 fit)."""
    df = pd.read_csv(PRIVATE / "compact_cox_elastic_net_coefficients_gse39671.csv")
    core = json.loads((REPO / "FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json").read_text())
    assert len(df) == 30 and set(df.gene) == set(core["signature"]["genes"])
    pos = set(df.gene[df.coefficient > 0])
    assert pos == set(core["signature"]["positive_coefficient_genes"]), "sign mismatch"
    return df


def study_a_external() -> tuple[pd.DataFrame, dict]:
    """GSE22762 (n = 70): locked risk scores recomputed from measured expression,
    frozen GSE39671 scaler and frozen coefficients; checked against the locked
    prediction file and frozen statistics."""
    import joblib
    from lifelines import CoxPHFitter
    from lifelines.statistics import logrank_test
    from lifelines.utils import concordance_index

    X = pd.read_csv(PRIVATE / "gse22762_X_gene_aligned.tsv.gz", sep="\t", index_col=0)
    S = pd.read_csv(PRIVATE / "gse22762_survival_aligned.csv").set_index("patient_id")
    L = pd.read_csv(PRIVATE / "compact_gse22762_external_predictions_locked.csv").set_index("patient_id")
    feat = json.loads((PRIVATE / "compact_cox_elastic_net_feature_list_gse39671.json").read_text())
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc = joblib.load(PRIVATE / "compact_cox_elastic_net_scaler_gse39671.joblib")
    coef = study_a_coefficients().set_index("gene").loc[feat, "coefficient"]
    metrics = json.loads((PRIVATE / "compact_gse22762_external_validation_metrics_locked.json").read_text())
    assert list(X.index) == list(S.index) == list(L.index)
    Z = (X[feat] - sc.mean_) / sc.scale_            # development-cohort standardisation
    lp = Z.values @ coef.values
    assert np.max(np.abs(lp - L.risk_score_log_partial_hazard.values)) < 1e-10
    thr = metrics["training_median_threshold"]
    high = L.risk_score_log_partial_hazard.values >= thr
    assert (np.where(high, "high", "low") == L.risk_group_training_median.values).all()
    t, e = S.time_years.values, S.event.values.astype(int)
    assert np.allclose(t, L.time_years.values, rtol=0, atol=1e-12) and (e == L.event.values).all()
    c = concordance_index(t, -lp, e)
    lr = logrank_test(t[high], t[~high], e[high], e[~high])
    cph = CoxPHFitter().fit(pd.DataFrame({"t": t, "e": e, "g": high.astype(int)}), "t", "e")
    hr = float(cph.hazard_ratios_["g"])
    hr_ci = tuple(np.exp(cph.confidence_intervals_.values[0]))
    _close(c, FREEZE["A_ext_c"], 1e-8, "A C-index")
    _close(lr.p_value, FREEZE["A_logrank_p"], 1e-7, "A log-rank")
    _close(hr, FREEZE["A_hr"], 1e-4, "A HR")
    _close(hr_ci, FREEZE["A_hr_ci"], 1e-4, "A HR CI")
    assert high.sum() == FREEZE["A_high"] and (~high).sum() == FREEZE["A_low"]
    df = pd.DataFrame({"time_years": t, "event": e, "risk_score": lp,
                       "group": np.where(high, "high", "low")}, index=X.index)
    df = pd.concat([df, Z.add_prefix("z_")], axis=1)
    stats = {"cindex": c, "cindex_ci": FREEZE["A_ext_ci"], "hr": hr, "hr_ci": hr_ci,
             "logrank_p": lr.p_value, "threshold": thr, "n": len(df),
             "events": int(e.sum()), "high": int(high.sum()), "low": int((~high).sum()),
             "events_high": int(e[high].sum()), "events_low": int(e[~high].sum()),
             "genes": feat}
    return df, stats


def study_a_nested() -> dict:
    d = jload("E04_results.json")
    folds = [f["cindex"] for f in d["folds"]]
    _close(folds, FREEZE["A_folds"], 1e-8, "E04 folds")
    m, s = float(np.mean(folds)), float(np.std(folds, ddof=1))
    _close(m, FREEZE["A_nested_mean"], 1e-8, "E04 mean")
    _close(s, FREEZE["A_nested_sd"], 1e-8, "E04 SD")
    return {"folds": folds, "mean": m, "sd": s,
            "penalties": [f["penalty"] for f in d["folds"]],
            "overlap": [f["overlap_with_original"] for f in d["folds"]],
            "bootstrap_success": sum(f["bootstrap_success"] + sum(i["success"] for i in f["inner"])
                                     for f in d["folds"])}


# ------------------------------------------------------------------ Study B
def study_b_cohorts() -> dict:
    """Eligible CLL-map population and site counts recomputed from the
    participant table with the locked eligibility rules (run.py data())."""
    p = pd.read_csv(PRIVATE / "participants.5m5qqp.tsv", sep="\t").set_index("participant_id")
    ex = {"CRC-0007", "CRC-0011", "CRC-0028", "CRC-0033", "DFCI-5053", "JB-0010", "GCLL-0136"}
    a = p.loc[~p.index.isin(ex) & (p.tumor_type == "CLL") & (p.treatment_status_at_samp == "Untreated")
              & ~p.cohort.isin(["UCSD", "GCLLSG"]) & (p.set_clinical_expression_clusters == "Yes")
              & ((p.set_clinical_genomic_treatment_naive_mcll == "Yes")
                 | (p.set_clinical_genomic_treatment_naive_ucll == "Yes"))].sort_index()
    assert len(a) == 364
    m = a[a.ffs_days > 0]
    out = {k: {"n": int(len(g)), "events": int(g.ffs.sum()), "censored": int(len(g) - g.ffs.sum())}
           for k, g in m.groupby("cohort")}
    assert out == {"DFCI": {"n": 98, "events": 44, "censored": 54},
                   "ICGC": {"n": 253, "events": 155, "censored": 98},
                   "NHLBI": {"n": 10, "events": 9, "censored": 1}}, out
    # independent check of the clinical-only held-out C-index from age + IGHV
    art = jload("E05_model_artifacts.json")["clinical"]
    te = m[m.cohort == "DFCI"]
    Xc = np.c_[te.age_at_reference_sample.astype(float), (te.IGHV_mut == "unmutated").astype(float)]
    s = ((Xc - np.array(art["mean"])) / np.array(art["scale"])) @ np.array(art["coef"])
    _close(harrell(te.ffs_days.values.astype(float), te.ffs.values.astype(int), s),
           FREEZE["B_c"]["clinical"], 1e-8, "B clinical C (recomputed)")
    out["eligible_total"] = 364
    out["zero_day_excluded"] = int((a.ffs_days == 0).sum())
    return out


def harrell(t, e, r):
    v = (e[:, None] == 1) & ((t[:, None] < t[None, :]) | ((t[:, None] == t[None, :]) & (e[None, :] == 0)))
    return float(((r[:, None] > r[None, :]) + .5 * (r[:, None] == r[None, :]))[v].mean())


def study_b_results() -> dict:
    r5, r6, r7 = jload("E05_results.json"), jload("E06_results.json"), jload("E07_results.json")
    cal, v = jload("E06_calibration_uncertainty.json"), jload("verification.json")
    out = {"c": {}, "ci": {}}
    for m in MODELS:
        out["c"][m] = r5["models"][m]["test_cindex"]
        out["ci"][m] = tuple(r5["bootstrap"]["ci"][m])
        _close(out["c"][m], FREEZE["B_c"][m], 1e-8, f"B C {m}")
        _close(out["ci"][m], FREEZE["B_ci"][m], 1e-8, f"B CI {m}")
    out["diff"] = {k: (d["delta"], tuple(d["ci"])) for k, d in r5["bootstrap"]["differences"].items()}
    _close(out["diff"]["combined-clinical"][0], FREEZE["B_delta"], 1e-8, "delta")
    _close(out["diff"]["combined-clinical"][1], FREEZE["B_delta_ci"], 1e-8, "delta CI")
    out["n_boot"] = r5["bootstrap"]["valid"]
    assert out["n_boot"] == 5000
    for key, h in (("auc", "auc"), ("brier", "brier")):
        for yr in ("1", "3"):
            vals = tuple(r6[m][yr][h] for m in MODELS)
            _close(vals, FREEZE[f"{key}{yr}"], 5e-7, f"{key}{yr}")
            out[f"{key}{yr}"] = vals
    out["ibs"] = tuple(r6[m]["integrated_brier"] for m in MODELS)
    _close(out["ibs"], FREEZE["ibs"], 5e-7, "IBS")
    out["e06"] = r6
    out["cal_unc"] = cal
    comb3 = r6["combined"]["3"]
    _close(comb3["predicted"], FREEZE["pred3"], 5e-7, "pred3")
    _close(comb3["observed"], FREEZE["obs3"], 5e-7, "obs3")
    # calibration groups: archived Greenwood CIs must align with archived point estimates
    for m in MODELS:
        for yr in ("1", "3"):
            for g, u in zip(r6[m][yr]["calibration_groups"], cal[m][yr]["groups"]):
                assert g["n"] == u["n"] and abs(g["observed"] - u["observed"]) < 1e-12
    vc = v["model_checks"]["combined"]
    _close(vc["binary_hr"]["hr"], FREEZE["B_hr"], 1e-8, "B HR")
    _close(vc["binary_hr"]["ci"], FREEZE["B_hr_ci"], 1e-8, "B HR CI")
    _close(vc["logrank_p"], FREEZE["B_logrank_p"], 1e-12, "B log-rank")
    out["km_stats"] = {"hr": vc["binary_hr"]["hr"], "hr_ci": tuple(vc["binary_hr"]["ci"]),
                       "logrank_p": vc["logrank_p"], "high": r5["models"]["combined"]["high"],
                       "threshold": r5["models"]["combined"]["threshold"]}
    sens = {"primary": r5["models"]["combined"]["test_cindex"],
            "zero_day": r7["zero_day"]["combined"]["test_cindex"],
            "no_y": r7["sensitivity"]["combined27"]["test_cindex"],
            "sex_adj": r7["sensitivity"]["combined_sex"]["test_cindex"]}
    for k in sens:
        _close(sens[k], FREEZE["sens"][k], 5e-7, f"sens {k}")
    out["sens"] = sens
    out["sens_paired"] = {k: (d["delta"], tuple(d["ci"])) for k, d in r7["paired"].items()}
    out["primary_ci"] = out["ci"]["combined"]
    return out


def dfci_predictions():
    """Patient-level held-out DFCI predictions (private). Returns None when the
    archived file is unavailable; never reconstructed from aggregates."""
    p = PRIVATE / "E05_heldout_predictions.csv"
    if not p.exists():
        return None
    df = pd.read_csv(p, index_col=0)
    assert len(df) == 98 and int(df.event.sum()) == 44
    for m in MODELS:
        _close(harrell(df.time.values.astype(float), df.event.values.astype(int), df[m].values),
               FREEZE["B_c"][m], 1e-8, f"DFCI pred {m}")
    return df
