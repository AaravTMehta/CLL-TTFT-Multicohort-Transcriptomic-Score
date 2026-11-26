# Phase 7 — Publication-quality figure library (HOSA CLL)

Five multi-panel figures (all panels rendered from verified data), per-panel exports, two HOSA poster sets (plus an optional Study B KM poster figure, P6), captions, provenance and QC. Built from the frozen Phase 4/5 results and the September model **without fitting or optimising any model**.

## Contents
`MANIFEST.md` (master manifest and source provenance) · `captions/CAPTIONS.md` · `quality_control/QC_REPORT.md`, `qc_report.json` · `scripts/` · `figures/{publication,individual_panels,poster,poster_strict}` · `source_data/aggregate`

## Reproduce
```
pip install matplotlib==3.11.* lifelines==0.30.* scikit-learn joblib pandas numpy pillow
export CLL_PRIVATE=/path/to/private_inputs   # patient-level files listed in MANIFEST.md (S1–S7)
cd phase7/scripts
python fig1_design.py && python fig2_signature_validation.py && python fig3_clinical_genomic.py \
  && python fig4_reliability.py && python fig5_framework.py && python poster_figures.py
python verify_recovered_predictions.py
python qc.py
```
Each script stops with an assertion error if any value differs from the scientific freeze. Fig. 3c uses the archived `E05_heldout_predictions.csv` (private). Run `python verify_recovered_predictions.py` to re-check that file against the freeze before plotting.

## Data handling
Patient-level inputs, patient-level display tables (`source_data/private/`) and held-out predictions are excluded from Git (see `.gitignore`) and stay in the authorised Drive archive. Exported figures contain no sample or participant identifiers. The historical September model and all earlier scripts are untouched.

## HOSA image-count note
The 2026–27 guidelines allow 2–5 images but do not say whether a multi-panel composite counts as one image. `figures/poster/` uses two composites (P3, P4). `figures/poster_strict/` has five single-element images for a strict reading. Confirm the interpretation with the chapter advisor. See QC_REPORT §6 for the poster area budget.

## AI assistance and student review
These figures, scripts, captions and QC were produced with AI assistance (Claude, Anthropic) on 2026-11-26, using the student researchers' frozen data and results. The AI did not change any result. Before the figures are used, the student researchers must:
- [ ] re-run the scripts and `qc.py` and confirm "QC failures: none"
- [ ] check every caption number against `phase4/SCIENTIFIC_FREEZE.md`
- [ ] be able to explain each panel, including why Study A and Study B are separate, what a C-index and its CI mean, why the incremental gain is inconclusive, and why calibration shows overestimation
- [ ] decide with the advisor on the HOSA image-count interpretation
- [ ] disclose AI assistance as the HOSA rules and the advisor require
