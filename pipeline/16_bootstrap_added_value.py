"""Step 16 — Bootstrap 95% CIs for the added value of expression over IGHV and genomics in CLL-map (post hoc).

Replaces the approximate intervals in step 12. Uses step 12's predictions (no refitting):
  CV:   for each of the 10 repeats, the out-of-fold risk of every model (z-scored within its test fold) gives one
        pooled, cohort-stratified Harrell's C per model. Patients are resampled with replacement within cohort
        (2,000 resamples, seed 20261204); in each resample the C difference is computed for every repeat and
        averaged over repeats. 95% CI = 2.5th-97.5th percentile. This captures patient-sampling uncertainty
        given the fitted procedure; fold-split variation is averaged out by the 10 repeats.
  LOCO: models trained on one CLL-map cohort and tested on the other (fixed models, so the bootstrap of the
        test patients is a standard external-validation interval).
Models: G = IGHV + genomics + age + sex; I = IGHV; X = expression score; XM = expression trained with microarray
cohorts added; GX / GXM / IX = combinations (stacked, out-of-fold).
"""
import numpy as np
import pandas as pd
from cllttft.paths import RESULTS, write_json
from cllttft import cli
from cllttft.cllmap import cohort
from cllttft.metrics import cindex, pair_counts

B, SEED = 2000, 20261204
COMPARE = [("X", "G"), ("XM", "G"), ("GX", "G"), ("GXM", "G"), ("IX", "I"), ("X", "I"), ("GX", "X")]
c = cohort()
A = cli.parse()
SRC = RESULTS / ("12_integrated_cllmap" + A.sfx)
oof = pd.read_csv(SRC / "oof_risks.csv", index_col=0)
models = [m for m in ["G", "I", "X", "XM", "GX", "GXM", "IX"] if m in oof.columns]
reps = sorted(oof["repeat"].unique())
ids = c.index.values
coh = c.cohort.values
T, E = c.time_years.values, c.event.values
R = {r: oof[oof["repeat"] == r].loc[ids, models].values for r in reps}   # patients x models, same order as c

groups = {k: np.where(coh == k)[0] for k in np.unique(coh)}


def c_all(idx):
    """dict model -> mean over repeats of cohort-stratified C on resampled patients idx."""
    out = {}
    for j, m in enumerate(models):
        vals = []
        for r in reps:
            tot = np.zeros(3)
            for k, g in idx.items():
                tot += pair_counts(T[g], E[g], R[r][g, j])
            vals.append((tot[0] + 0.5 * tot[2]) / tot.sum())
        out[m] = float(np.mean(vals))
    return out


point = c_all(groups)
rng = np.random.default_rng(SEED)
boots = []
for b in range(B):
    idx = {k: rng.choice(g, len(g), replace=True) for k, g in groups.items()}
    boots.append(c_all(idx))
    if (b + 1) % 500 == 0:
        print(f"bootstrap {b + 1}/{B}", flush=True)
bt = pd.DataFrame(boots)
res = {"n": int(len(c)), "events": int(E.sum()), "B": B, "seed": SEED, "cv_pooled_stratified_C": point,
       "cv_C_ci": {m: [float(bt[m].quantile(0.025)), float(bt[m].quantile(0.975))] for m in models}, "cv_differences": {}}
for a, b_ in COMPARE:
    d = bt[a] - bt[b_]
    res["cv_differences"][f"{a}-{b_}"] = {"diff": point[a] - point[b_], "ci": [float(d.quantile(0.025)), float(d.quantile(0.975))],
                                          "frac_boot_le_0": float((d <= 0).mean())}
    print(f"CV  {a:>3s} - {b_:<3s} {point[a] - point[b_]:+.3f}  ({d.quantile(0.025):+.3f} to {d.quantile(0.975):+.3f})")

loco = pd.read_csv(SRC / "loco_risks.csv", index_col=0)
res["loco"] = {}
for held in ("ICGC", "DFCI"):
    L = loco[loco.heldout == held]; y = c.loc[L.index]
    t, e = y.time_years.values, y.event.values
    rng = np.random.default_rng(SEED)
    bi = [rng.integers(0, len(t), len(t)) for _ in range(B)]
    entry = {"n": int(len(t)), "C": {m: cindex(t, e, L[m].values) for m in models}, "differences": {}}
    for a, b_ in COMPARE:
        d = np.array([cindex(t[i], e[i], L[a].values[i]) - cindex(t[i], e[i], L[b_].values[i]) for i in bi])
        entry["differences"][f"{a}-{b_}"] = {"diff": entry["C"][a] - entry["C"][b_],
                                             "ci": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]}
    res["loco"][f"test_{held}"] = entry
    print(f"LOCO test {held}: X-G {entry['differences']['X-G']['diff']:+.3f} {entry['differences']['X-G']['ci']}, "
          f"GX-G {entry['differences']['GX-G']['diff']:+.3f} {entry['differences']['GX-G']['ci']}")
write_json("16_bootstrap_added_value" + A.sfx, "bootstrap_added_value.json", res)
