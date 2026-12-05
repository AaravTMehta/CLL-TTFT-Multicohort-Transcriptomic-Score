# Model 2 (locked) — pre-registered Addendum 1 (OSF vepmd)

Developed on GSE39671 only (n = 130, 67 events). No external cohort was read during development.

**Chosen:** C1 — Ridge Cox on the 50 most variable development genes, penalizer 10 (lifelines scale), l1_ratio 0.
Rule applied: best mean outer-fold C was C1_k100_p10 (0.681); C1_k50_p10 (0.679) was within 0.01 and uses fewer genes, so it was chosen.

**Internal estimate of the whole selection procedure (repeated nested CV, 10 × 5 outer, 3-fold inner):** C = 0.663 (SD 0.075; 2.5–97.5 percentile 0.492–0.774).

Files: `model2_locked_weights.csv` (gene, development mean, development SD, weight), `model2_locked_meta.json`, `selection_table.csv` (all 15 candidates), `nested_outer_folds.csv`, `SHA256SUMS`. Code: `pipeline/02_develop_model2.py` (until Dec 4, 2026: `analyses/wp7_model2_develop.py`; the folder was `model2/`). Re-running it regenerates this lock into `results/02_model2_development/` and checks it here.

Note: run 1 had an implementation bug in the elastic-net candidate (C3): the alpha path stopped early, so the registered penalty was not reached and C3 kept 0 genes. Fixed (single-alpha fit, verified against the path where it completed) and fully re-run before locking; run 1 log kept in `legacy/dec2026_model2_development_logs/run1_ELASTICNET_BUG.log`. Ridge candidates and the chosen model were identical in both runs.

Scoring external cohorts: z-score each locked gene within the cohort, apply weights; genes not measured = 0 (count reported).
