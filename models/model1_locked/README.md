# Locked 30-gene model

Ridge Cox model (lifelines `CoxPHFitter`, penalizer 1.0, l1_ratio 0.0) for time to first treatment in CLL, fit on all 130 GSE39671 patients. File names say "elastic_net" for historical reasons (selection stage); the fitted model is Ridge.

**Do not modify any file here.** Verify integrity with:
```
sha256sum -c SHA256SUMS        # macOS: shasum -a 256 -c SHA256SUMS
```
Verified Dec 2, 2026: external C-index recomputed from the locked GSE22762 predictions = 0.7198 (n = 70, 35 events); model coefficients identical to the coefficient table. Patient-level predictions are not stored in this repository.

Location history: this folder was `model/locked/` until Dec 4, 2026 (as cited in OSF u5fsh; see commit 79a77b0). Files were moved unchanged; the hashes above still verify. The `.joblib` model object was added on Dec 4, 2026 from the June 3, 2026 Drive copy; its hash matches the Dec 2 `SHA256SUMS` entry. Sanity gate: `pipeline/01_reproduce_model1.py`.
