# Pre-registration Addendum 1 — Model 2

Registered on OSF: https://osf.io/vepmd (Open-Ended Registration, Dec 2, 2026; embargoed until 2027-06-02). Addendum to https://osf.io/u5fsh.
Registered before Model 2 was developed and before any external cohort was scored with Model 1 or Model 2.

Title: Addendum 1 to osf.io/u5fsh: development and multicohort validation of a pre-specified expression-program model for time to treatment in CLL

## 1. Reason for this addendum
The pre-registered random-signature test (WP1 of osf.io/u5fsh, run Dec 2, 2026) found that the locked 30-gene model beats random genome-wide gene sets (empirical p = 0.005) but not random 30-gene sets drawn from the 100 most variable development genes (p = 0.55; null mean C = 0.721). The prognostic signal therefore appears to belong to a high-variance expression program rather than to the specific 30 genes. This addendum pre-specifies one new model built to capture that program directly, chosen using development data only, and validated in cohorts not yet scored. The original registration is unchanged; the locked 30-gene model remains Model 1 and all of its analyses proceed as registered.

## 2. What is already known at the time of this addendum
- Outcomes seen: GSE39671 (130), GSE22762 GPL570 (70); WP1 results above; WP4 of osf.io/u5fsh (calibration slope 2.58, 95% CI 1.48–3.69, i.e. risk differences too compressed; time-dependent AUC 0.77–0.79 at 1–3 years in the same 70 patients).
- Not yet scored with any model for time to treatment: GSE22762 U133A/B (31 patients, 21 events) and CLL-map ICGC + DFCI (335 patients, 178 events). CLL-map failure-free survival was previously analysed with a different, refitted panel (disclosed in osf.io/u5fsh).

## 3. Model 2 development (GSE39671 only; n = 130, 67 events)
Candidate models (fixed list; nothing added after results are seen):
- C1 — Ridge Cox on top-k variance genes, k in {50, 100, 200, 500}, penalizer in {0.1, 1, 10}, l1_ratio = 0.
- C2 — Program score: first principal component of the top-100-variance genes (z-scored), sign oriented so higher = higher hazard; one Cox coefficient.
- C3 — Elastic-net Cox on top-500 variance genes, penalizer in {0.1, 1}, l1_ratio = 0.5.

Selection: repeated nested cross-validation (10 repeats x 5 outer folds; 3-fold inner CV) in GSE39671 only. Variance filtering, standardization, PCA and tuning happen inside each training fold. The candidate family/settings with the highest mean outer-fold Harrell's C is chosen; if two are within 0.01, the one with fewer genes is chosen. The repeated nested-CV mean, SD and 95% interval are reported as Model 2's internal estimate.

The chosen configuration is refit on all 130 development patients and locked (gene list, coefficients/loadings, standardization, development-median threshold), with SHA-256 hashes committed to the code repository before any external scoring.

## 4. Model 2 validation
- Cohorts: GSE22762 GPL570 (n = 70; outcomes previously seen — reported but not primary), GSE22762 U133A/B (n = 31), CLL-map ICGC (n = 240) and DFCI (n = 95). Same eligibility, endpoint and cross-platform rules as osf.io/u5fsh (within-cohort z-scoring; unmeasured genes z = 0, counts reported).
- Primary endpoint: Harrell's C in CLL-map (ICGC + DFCI pooled, Cox stratified by cohort), with 5,000-bootstrap 95% CI. Secondary: each cohort separately; median-threshold HR (labelled not fully locked).
- Model 1 vs Model 2: paired difference in C in each external cohort with paired bootstrap 95% CI. Model 2 is called better only if the pooled CLL-map CI excludes 0.
- Beyond IGHV: WP3b of osf.io/u5fsh repeated for Model 2 (Cox stratified by cohort: TTT ~ score + IGHV; likelihood-ratio test; change in C).
- IGHV association: WP3a AUCs repeated for Model 2 in the same cohorts.
- All results reported whether Model 2 is better, equal or worse than Model 1.

## 5. Rules
No external cohort is used for any Model 2 choice. No candidate is added after results are seen. Deviations are reported with reasons.
