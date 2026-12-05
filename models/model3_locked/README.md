# Model 3 (locked Dec 4, 2026) — multicohort expression model

**Not pre-registered.** Developed after the outcomes of all four cohorts had been seen (Models 1–2 work). Honest performance comes from nested leave-one-cohort-out validation (`pipeline/11_multicohort_loco.py`), in which each cohort's outcomes never influenced its own model or configuration.

| | |
|---|---|
| Training data | GSE39671 (130/67), GSE22762 GPL570 (70/35), CLL-map ICGC (240/131), CLL-map DFCI (95/47) — 535 patients, 280 treatment events |
| Genes | 200, ranked by average within-cohort variance (unsupervised; no outcome used for gene choice) |
| Model | Ridge Cox, penalizer 1 (mean log-likelihood scale), Breslow ties, baseline hazard stratified by cohort |
| Selection rule | best mean LOCO C over 16 fixed configurations; within 0.005 → fewer genes (`pipeline/14_lock_multicohort_model.py`) |
| Scoring a new cohort | z-score each model gene within the cohort; risk = Σ weight × z (higher = earlier treatment). Needs a batch of samples. |

Files: `model3_locked_weights.csv` (gene, weight), `model3_locked_meta.json`, `SHA256SUMS`. Verify with `sha256sum -c SHA256SUMS`.
`apparent_C_training_not_for_reporting` in the meta file is training-set performance and must not be reported as validation.
Note: CLL-map symbols were harmonised with the single alias IL8→CXCL8 for this model (see `src/cllttft/cllmap.py`).
The meta file (hashed, not edited) points to `results/o2_multicohort_loco.json`; that file is now `results/11_multicohort_loco/multicohort_loco.json`.
