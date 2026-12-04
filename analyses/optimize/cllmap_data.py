"""CLL-map loaders for the model-optimization analyses (Dec 4, 2026).

Cohort rule = WP0 (fixed Dec 2, before any scoring): RNA-seq available, untreated at sampling,
cohort ICGC or DFCI, no treatment starting on or before the sample day. TTFT: event = first
treatment starting > 0 days after sample; otherwise censored at last follow-up (os_days).
Expected: 335 patients, 178 events (ICGC 240/131, DFCI 95/47).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DATA  # noqa: E402

GENOMIC = {  # icomut column -> short name; binarised as value > 0.5
    "CN_del_17p": "del17p", "SMG_mutsig_TP53": "TP53mut", "CN_del_11q": "del11q",
    "SMG_mutsig_ATM": "ATMmut", "CN_amp_12": "tri12", "CN_del_13q14.3": "del13q",
    "SMG_mutsig_NOTCH1": "NOTCH1mut", "SMG_mutsig_SF3B1": "SF3B1mut", "SMG_mutsig_BIRC3": "BIRC3mut",
    "SMG_mutsig_EGR2": "EGR2mut", "SMG_mutsig_XPO1": "XPO1mut", "SMG_mutsig_NFKBIE": "NFKBIEmut",
    "SMG_mutsig_POT1": "POT1mut", "SMG_mutsig_MYD88": "MYD88mut",
}


def cohort():
    p = pd.read_csv(DATA / "participants.kpqxtc.tsv", sep="\t")
    t = pd.read_csv(DATA / "treatments.byli0k.tsv", sep="\t")
    e = p[(p.has_rna == "Yes") & (p.treatment_status_at_samp == "Untreated") & p.cohort.isin(["ICGC", "DFCI"])].copy()
    e = e[~e.participant_id.isin(set(t[t.start_days_from_samp <= 0].participant_id))]
    ft = t[t.start_days_from_samp > 0].groupby("participant_id").start_days_from_samp.min()
    e["event"] = e.participant_id.map(ft).notna().astype(int)
    e["time_years"] = e.participant_id.map(ft).fillna(e.os_days) / 365.25
    e = e.set_index("participant_id")
    assert len(e) == 335 and e.event.sum() == 178, (len(e), e.event.sum())
    ic = pd.read_csv(DATA / "icomut_data.20220413.tsv", sep="\t", low_memory=False).set_index("Samples")
    g = (ic.reindex(e.index)[list(GENOMIC)] > 0.5).astype(float)
    g[ic.reindex(e.index)[list(GENOMIC)].isna()] = np.nan
    g.columns = list(GENOMIC.values())
    e = e.join(g)
    e["U_CLL"] = (e.IGHV_mut == "unmutated").astype(float).where(e.IGHV_mut.notna())
    e["male"] = (e.gender == "male").astype(float)
    e["age"] = e.age_at_reference_sample.astype(float)
    e["TP53_any"] = e[["del17p", "TP53mut"]].max(axis=1)
    e["ATM_any"] = e[["del11q", "ATMmut"]].max(axis=1)
    return e


def tpm(genes=None):
    """CLL-map TPM -> log2(TPM+1), patients x genes (gene symbols), restricted to the 335-patient cohort."""
    path = DATA / "cllmap_rnaseq_tpms_full.tsv.gz"
    df = pd.read_csv(path, sep="\t", index_col=0)
    return df
