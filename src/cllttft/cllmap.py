"""CLL-map (Knisbacher et al., Nat Genet 2022) — TTFT cohort, genomics and RNA-seq expression.

Cohort rule (fixed Dec 2, 2026 in the WP0 inventory, before any scoring): RNA-seq available, untreated at
sampling, cohort ICGC or DFCI (UCSD excluded: same centre as the development cohort), no treatment starting on
or before the sample day. TTFT: event = first treatment starting > 0 days after sample; otherwise censored at
last follow-up (os_days, verified as days from sample). Expected: 335 patients, 178 events
(ICGC 240 / 131, DFCI 95 / 47).
"""
import numpy as np
import pandas as pd
from .paths import DATA, CACHE

TPM_FILE = "cllmap_rnaseq_tpms_full.tsv.gz"


def _cache(name):
    """Cache path tagged with the TPM file's manifest SHA-256, so a changed input never reuses an old cache
    (step 00 checks the file against the manifest)."""
    from .inputs import manifest
    tag = manifest().set_index("file").sha256[TPM_FILE][:12]
    return CACHE / f"{name}_{tag}.pkl"
# GENCODE v19 symbol in the TPM file -> current symbol used on the arrays.
# Multicohort modelling (steps 11-14, Model 3) was run and locked with the single alias below; it is kept
# frozen so that Model 3 regenerates exactly. Locked-model scoring (step 05) uses the complete list.
ALIASES_MULTICOHORT = {"IL8": "CXCL8"}
ALIASES_SCORING = {"IL8": "CXCL8", "IGJ": "JCHAIN", "KIAA0125": "FAM30A"}

GENOMIC = {  # iCoMut column -> short name; binarised as value > 0.5
    "CN_del_17p": "del17p", "SMG_mutsig_TP53": "TP53mut", "CN_del_11q": "del11q",
    "SMG_mutsig_ATM": "ATMmut", "CN_amp_12": "tri12", "CN_del_13q14.3": "del13q",
    "SMG_mutsig_NOTCH1": "NOTCH1mut", "SMG_mutsig_SF3B1": "SF3B1mut", "SMG_mutsig_BIRC3": "BIRC3mut",
    "SMG_mutsig_EGR2": "EGR2mut", "SMG_mutsig_XPO1": "XPO1mut", "SMG_mutsig_NFKBIE": "NFKBIEmut",
    "SMG_mutsig_POT1": "POT1mut", "SMG_mutsig_MYD88": "MYD88mut",
}
GENOMIC_PANEL = ["U_CLL", "TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut", "BIRC3mut",
                 "EGR2mut", "XPO1mut", "NFKBIEmut", "POT1mut", "MYD88mut", "age", "male"]


def cohort():
    """One row per eligible patient (index = participant_id) with TTFT, IGHV, genomics and demographics."""
    p = pd.read_csv(DATA / "participants.kpqxtc.tsv", sep="\t")
    t = pd.read_csv(DATA / "treatments.byli0k.tsv", sep="\t")
    e = p[(p.has_rna == "Yes") & (p.treatment_status_at_samp == "Untreated") & p.cohort.isin(["ICGC", "DFCI"])].copy()
    e = e[~e.participant_id.isin(set(t[t.start_days_from_samp <= 0].participant_id))]
    first = t[t.start_days_from_samp > 0].groupby("participant_id").start_days_from_samp.min()
    e["event"] = e.participant_id.map(first).notna().astype(int)
    e["time_years"] = e.participant_id.map(first).fillna(e.os_days) / 365.25
    e = e.set_index("participant_id")
    assert len(e) == 335 and e.event.sum() == 178, (len(e), e.event.sum())

    ic = pd.read_csv(DATA / "icomut_data.20220413.tsv", sep="\t", low_memory=False).set_index("Samples")
    raw = ic.reindex(e.index)[list(GENOMIC)]
    g = (raw > 0.5).astype(float).where(raw.notna())
    g.columns = list(GENOMIC.values())
    e = e.join(g)
    e["U_CLL"] = (e.IGHV_mut == "unmutated").astype(float).where(e.IGHV_mut.notna())
    e["male"] = (e.gender == "male").astype(float)
    e["age"] = e.age_at_reference_sample.astype(float)
    e["TP53_any"] = e[["del17p", "TP53mut"]].max(axis=1)
    e["ATM_any"] = e[["del11q", "ATMmut"]].max(axis=1)
    return e


def _tpm_raw(ids):
    df = pd.read_csv(DATA / TPM_FILE, sep="\t", index_col=0)
    sym = df.pop("Description")
    missing = set(ids) - set(df.columns)
    assert not missing, f"{len(missing)} cohort patients lack RNA-seq, e.g. {sorted(missing)[:3]}"
    return df[list(ids)], sym


def log2tpm_multicohort(ids):
    """Expression for multicohort modelling: duplicate symbols -> mean TPM; genes with median TPM >= 1 across
    the cohort; log2(TPM + 1). Patients x genes. Cached to data/cache (not part of the repository)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = _cache("cllmap_log2tpm_multicohort")
    if path.exists():
        out = pd.read_pickle(path)
        if set(ids) <= set(out.index):
            return out.loc[list(ids)]
    tpm, sym = _tpm_raw(ids)
    tpm = tpm.groupby(sym.replace(ALIASES_MULTICOHORT).values).mean()
    out = np.log2(tpm[tpm.median(axis=1) >= 1.0] + 1).T
    out.to_pickle(path)
    return out


def log2tpm_for_genes(ids, genes):
    """Expression for scoring a locked model (WP2b rule): gene = sum of TPM over rows with the exact symbol;
    an older alias is used only if no exact row exists; log2(TPM + 1). Genes absent from the file are omitted."""
    tpm, sym = _tpm_raw(ids)
    inv_alias = {v: k for k, v in ALIASES_SCORING.items()}
    cols, mapping = {}, {}
    for g in genes:
        rows = sym.index[sym == g]
        used = g
        if len(rows) == 0 and g in inv_alias:
            used = inv_alias[g]; rows = sym.index[sym == used]
        if len(rows):
            cols[g] = tpm.loc[rows].sum(axis=0)
            mapping[g] = {"symbol_in_file": used, "n_rows": int(len(rows))}
    return np.log2(pd.DataFrame(cols) + 1), mapping


def log2tpm_all_genes_sum(ids):
    """Every gene symbol, scored with the locked-model rule (sum of TPM over exact-symbol rows; aliases mapped
    to current symbols when the current symbol is absent), log2(TPM + 1). Patients x genes. Cached."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = _cache("cllmap_log2tpm_sum_all")
    if path.exists():
        out = pd.read_pickle(path)
        if set(ids) <= set(out.index):
            return out.loc[list(ids)]
    tpm, sym = _tpm_raw(ids)
    g = tpm.groupby(sym.values).sum()
    for old, new in ALIASES_SCORING.items():
        if new not in g.index and old in g.index:
            g.loc[new] = g.loc[old]
    out = np.log2(g + 1).T
    out.to_pickle(path)
    return out
