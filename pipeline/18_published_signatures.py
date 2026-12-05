"""Step 18 — Benchmark published CLL prognostic signatures against Model 4 on the same patients (post hoc).

Signatures (config/published_signatures.json, sources verified Dec 4, 2026): Herold PS.8, Bou Samra 20-gene,
CD6, the CLL15 gene set and the Mosquera 290-gene set (weights refit on GSE39671 because no published weights are
available), and locked Model 1. None of them is refit on a test cohort. Each is scored as sum(weight x within-cohort z-score of
the gene); unmeasured genes contribute 0. A cohort is reported as "independent" only if the signature did not
use it for training or validation (per signature, see not_independent_in).

Per cohort: Harrell's C (bootstrap 95% CI, 1,000 resamples), and its percentile within two size-matched
random-signature references:
  lenient: 1,000 random gene sets from all measured genes, equal weights, signs from univariate Cox in GSE39671
           (GSE22762 when the test cohort is GSE39671);
  strict (as pre-registered WP1 null B): 500 random gene sets from the 500 most variable GSE39671 genes measured
           in the test cohort, ridge Cox (penalizer 1) refit on GSE39671, scored with within-cohort z-scores
           (not computed when the test cohort is GSE39671).
CLL-map: HR per SD adjusted for IGHV + genomics + age + sex (stratified by cohort), C within M-CLL, and the
Spearman correlation with Model 4's held-out score. Model 4 is reported with its nested held-out score.
"""
import json
import warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from cllttft.paths import RESULTS, CONFIG, write_json
from cllttft.inputs import require
from cllttft.microarray import load_cohort
from cllttft import cllmap
from cllttft.models import model1
from cllttft.metrics import cindex, bootstrap_cindex
from cllttft.cox import ridge_cox_strat, univariate_score

warnings.filterwarnings("ignore")
require("gse39671_X_gene_aligned.tsv.gz", "gse22762_X_gene_aligned.tsv.gz", "participants.kpqxtc.tsv", "Mosquera2019_Table_2.xlsx",
        "treatments.byli0k.tsv", "icomut_data.20220413.tsv", "cllmap_rnaseq_tpms_full.tsv.gz")
SEED, NNULL = 20261204, 1000
SIGS = {k: v for k, v in json.loads((CONFIG / "published_signatures.json").read_text()).items() if not k.startswith("_")}

# ---- expression per cohort (gene symbols, log2 scale) and survival
clin = cllmap.cohort()
Xc = cllmap.log2tpm_all_genes_sum(clin.index)
X = {}
for n in ("gse39671", "gse22762"):
    x, y = load_cohort(n); X[n.upper()] = (x, y[["time_years", "event"]])
for c in ("ICGC", "DFCI"):
    ids = clin.index[clin.cohort == c]
    X[f"CLLMAP_{c}"] = (Xc.loc[ids], clin.loc[ids, ["time_years", "event"]])
COHORTS = list(X)


def z(df):
    sd = df.std(ddof=0).replace(0, np.nan)
    return ((df - df.mean()) / sd).fillna(0.0)


def score(h, weights):
    x = X[h][0]; g = [k for k in weights if k in x.columns]
    return z(x[g]).values @ np.array([weights[k] for k in g]), len(g)


# ---- Mosquera gene list: Ensembl IDs -> symbols via the CLL-map GENCODE annotation (Name/Description columns)
for name, sg in SIGS.items():
    if sg.get("genes_from_file"):
        ens = pd.read_excel(cllmap.DATA / sg["genes_from_file"]).iloc[:, 0].astype(str).str.split(".").str[0]
        ann = pd.read_csv(cllmap.DATA / cllmap.TPM_FILE, sep="\t", usecols=[0, 1])
        ann["ens"] = ann.iloc[:, 0].str.split(".").str[0]
        sym = ann.set_index("ens").iloc[:, 1].replace(cllmap.ALIASES_SCORING)
        sg["genes"] = sorted({sym[e] for e in ens if e in sym.index})
        sg["n_ensembl_ids"], sg["n_symbols_mapped"] = int(len(ens)), len(sg["genes"])

# ---- signature weights
W = {}
for name, s in SIGS.items():
    if isinstance(s["genes"], dict):
        W[name] = dict(s["genes"])
    else:  # gene set: refit on GSE39671 with ridge Cox (penalizer 1)
        x, y = X[s["refit_on"]]; g = [k for k in s["genes"] if k in x.columns]
        b = ridge_cox_strat(z(x[g]).values, y.time_years.values, y.event.values, np.zeros(len(y)), 1.0)
        W[name] = dict(zip(g, b))
m1 = model1(); W["Model1_locked"] = dict(zip(m1.index, m1.weight))
INDEP = {**{k: v["not_independent_in"] for k, v in SIGS.items()}, "Model1_locked": ["GSE39671"]}

# ---- signs for the random reference (univariate Cox direction in a different cohort)
def signs_from(h):
    x, y = X[h]; zz = z(x)
    u = univariate_score(zz.values, y.time_years.values, y.event.values, np.zeros(len(y)))
    return pd.Series(np.sign(u), index=x.columns)
SIGN = {"GSE39671": signs_from("GSE39671"), "GSE22762": signs_from("GSE22762")}

out = {"signatures": {k: {kk: vv for kk, vv in v.items() if kk != "genes"} for k, v in SIGS.items()},
       "weights_used": W, "per_cohort": {}}
rng = np.random.default_rng(SEED)
for h in COHORTS:
    x, y = X[h]; T, E = y.time_years.values, y.event.values
    sg = SIGN["GSE22762" if h == "GSE39671" else "GSE39671"]
    pool = [g for g in x.columns if g in sg.index and sg[g] != 0 and x[g].std() > 0]
    zz = z(x[pool]); sgv = sg[pool].values
    m4 = pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_{h}.csv", index_col=0).risk.loc[x.index]
    res = {"Model4_main_heldout": {"C": cindex(T, E, m4.values), "ci": list(bootstrap_cindex(T, E, m4.values)), "independent": True}}
    null_cache, strict_cache = {}, {}
    if h != "GSE39671":
        xd, yd = X["GSE39671"]
        top = [g for g in xd.var().sort_values(ascending=False).index if g in x.columns and x[g].std() > 0][:500]
        zd, zt = z(xd[top]), z(x[top])
    for name, w in W.items():
        s, n_meas = score(h, w)
        k = len(w)
        if k not in null_cache:
            null_cache[k] = np.array([cindex(T, E, zz.values[:, i] @ sgv[i]) for i in
                                      (rng.choice(len(pool), k, replace=False) for _ in range(NNULL))])
        nl = null_cache[k]; C = cindex(T, E, s)
        strict = None
        if h != "GSE39671":
            if k not in strict_cache:
                vals = []
                for _ in range(500):
                    i = rng.choice(len(top), k, replace=False)
                    b = ridge_cox_strat(zd.values[:, i], yd.time_years.values, yd.event.values, np.zeros(len(yd)), 1.0)
                    vals.append(cindex(T, E, zt.values[:, i] @ b))
                strict_cache[k] = np.array(vals)
            st = strict_cache[k]
            strict = {"mean": float(st.mean()), "percentile": float((st < C).mean() * 100)}
        res[name] = {"C": C, "ci": list(bootstrap_cindex(T, E, s)), "genes_measured": n_meas, "genes_total": k,
                     "independent": h not in INDEP[name], "random_reference_mean": float(nl.mean()),
                     "percentile_vs_random": float((nl < C).mean() * 100), "strict_top_variance_reference": strict,
                     "spearman_with_model4": float(pd.Series(s).corr(pd.Series(m4.values), method="spearman"))}
    out["per_cohort"][h] = res
    print(h, {k: f"{v['C']:.3f}{'' if v['independent'] else '*'}" for k, v in res.items()})

# ---- CLL-map: added value over IGHV + genomics, and within M-CLL
cov = ["U_CLL", "TP53_any", "ATM_any", "tri12", "del13q", "NOTCH1mut", "SF3B1mut", "age", "male"]
scores = {}
for name, w in list(W.items()) + [("Model4_main_heldout", None)]:
    parts = []
    for h in ("CLLMAP_ICGC", "CLLMAP_DFCI"):
        if w is None:
            s = pd.read_csv(RESULTS / "11_multicohort_loco_composition_free" / f"heldout_risk_{h}.csv", index_col=0).risk.loc[X[h][0].index].values
        else:
            s, _ = score(h, w)
        parts.append(pd.Series((s - s.mean()) / s.std(), index=X[h][0].index))
    scores[name] = pd.concat(parts)
d0 = clin[cov + ["time_years", "event", "cohort", "IGHV_mut"]]
out["cllmap_adjusted"] = {}
for name, s in scores.items():
    d = d0.assign(score=s.loc[d0.index]).dropna(subset=cov)
    f = CoxPHFitter().fit(d[["score"] + cov + ["time_years", "event", "cohort"]], "time_years", "event", strata=["cohort"])
    m = d[d.IGHV_mut == "mutated"]
    out["cllmap_adjusted"][name] = {"HR_per_SD_adj_IGHV_genomics": float(np.exp(f.params_["score"])),
                                    "ci": list(map(float, np.exp(f.confidence_intervals_.loc["score"]))), "p": float(f.summary.loc["score", "p"]),
                                    "C_within_M_CLL": cindex(m.time_years, m.event, m.score), "independent_in_ICGC": name != "CD6"}
    print(f"{name:22s} CLL-map adj HR {np.exp(f.params_['score']):.2f} p {f.summary.loc['score', 'p']:.1e}  C(M-CLL) {out['cllmap_adjusted'][name]['C_within_M_CLL']:.3f}")
write_json("18_published_signatures", "published_signatures.json", out)
