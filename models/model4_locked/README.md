# Model 4 (locked Dec 4, 2026) — MAIN MODEL: composition-filtered multicohort expression score

**Not pre-registered.** Choosing this as the main model was decided on Dec 4, 2026, after the cell-composition analysis (step 15) had been run. Honest performance comes from nested leave-one-cohort-out validation (`pipeline/11_multicohort_loco.py --variant composition_free`), in which each cohort's outcomes never influenced its own model or configuration.

| | |
|---|---|
| Training data | GSE39671 (130/67), GSE22762 GPL570 (70/35), CLL-map ICGC (240/131), CLL-map DFCI (95/47): 535 patients, 280 treatment events |
| Gene universe | 10,290 genes: the 10,668 genes shared across platforms minus the 378 genes linked to platelet / myeloid / erythroid / T-NK content (`results/15_cell_composition/genes_dropped.csv`, defined from expression only) |
| Configuration | `uni_1000_p1`: the 1,000 genes with the largest stratified univariate Cox score, ridge Cox (penalizer 1), Breslow ties, baseline hazard stratified by cohort |
| Selection rule | best mean LOCO C over the 16 fixed configurations; within 0.005, fewer genes wins (`pipeline/14_lock_multicohort_model.py --variant composition_free`) |
| Held-out C (nested) | GSE22762 0.768 · ICGC 0.713 · DFCI 0.792 · GSE39671 0.642 |
| Scoring a new cohort | z-score each model gene within the cohort; risk = Σ weight × z (higher = earlier treatment). Needs a batch of samples. |

Files: `model4_locked_weights.csv` (gene, weight), `model4_locked_meta.json`, `SHA256SUMS`. Verify with `sha256sum -c SHA256SUMS`.
`apparent_C_training_not_for_reporting` in the meta file is training-set performance and must not be reported as validation.
