# Phase 7 quality-control report

Run `python scripts/qc.py`. It re-runs every figure script, so all `FREEZE` assertions in `scripts/data.py` are run again, and writes `qc_report.json`.

## 1. Numerical verification (independent recomputation)

| Check | Method | Result |
|---|---|---|
| Study A risk scores | Measured GSE22762 expression × frozen GSE39671 scaler × frozen coefficients, compared with the locked prediction file | max abs difference 8 × 10⁻¹⁶ |
| Study A risk groups | Locked development median (−0.05566), ≥ rule | 42 high / 28 low; identical to locked file; no ties at threshold |
| Study A C-index | lifelines `concordance_index` | 0.7197909863 (freeze 0.719790986) |
| Study A HR | univariable Cox on group | 3.9491 (1.6296–9.5699) |
| Study A log-rank | lifelines `logrank_test` | P = 0.00104315 |
| Study A risk table | counts with time ≥ t | Low 28/18/14/10/5/1; High 42/18/11/9/3/0 at 0–5 y |
| Study A events by group | — | high 28/42, low 7/28 |
| Nested CV (E04) | mean and sample SD of the 5 archived folds | 0.671791 ± 0.057550; 3,000/3,000 bootstrap fits |
| Study B cohorts | locked eligibility filter re-applied to `participants.5m5qqp.tsv` | 364 eligible; ICGC 253/155, DFCI 98/44, NHLBI 10/9; 3 zero-day excluded |
| Study B clinical C-index | DFCI age + IGHV scored with archived ICGC artifacts; pair-count C | 0.7059105431 (freeze 0.705910543), 3,130 comparable pairs |
| Study B molecular/combined C, CIs, Δ | archived E05 JSON | match the freeze to 1e-8 |
| AUC, Brier, IBS, calibration | archived E06 JSON | match the freeze to 5e-7; group n and observed values identical across E06_results and E06_calibration_uncertainty |
| Sensitivity C-indices | archived E07 JSON | 0.733227 / 0.733227 / 0.732907 / 0.734185 |
| Recovered DFCI predictions (S13) | identity vs locked DFCI selection; clinical column recomputed from age + IGHV; three C-indices; 52/46 groups at locked threshold; Cox HR and log-rank; replay of archived `run.py` `evaluate` (IPCW AUC, Brier, IBS, mean predicted risk) and `bootstrap` (seed 20261126) | all match the freeze/archived JSON (HR 4.997232, P 2.4868 × 10⁻⁶; AUC/Brier/IBS to 1e-10; all 5,000-resample CIs and paired Δ identical); SHA-256 identical to the copy inside the recovered zip |
| Study B risk table (Fig. 3c) | counts with time ≥ t | Low 46/38/34/31/28/19/8/0; High 52/30/21/16/10/4/1/0 at 0–14 y (2-y steps) |
| Coefficient study | coefficient file vs September core-metrics sign lists | 12 positive / 18 negative; same gene sets; Study B coefficients not used in Fig. 2 |

## 2. Rendering checks (automated)

- Minimum font size: publication figures ≥ 5.0 pt (Nature minimum 5 pt, maximum 7 pt for non-label text; panel labels 8 pt bold). Poster figures ≥ 24 pt at print size.
- Fonts: Arial/Helvetica are not installed in the build environment. **Liberation Sans** (metrically identical to Arial) is used and embedded as TrueType (Type 42) in every PDF. SVGs keep live `<text>` with the font stack `'Arial', 'Helvetica', 'Liberation Sans'`, so they display in Arial on systems that have it.
- PDFs: all fonts embedded, text not outlined (editable in Illustrator/Inkscape).
- PNG: publication figures at 600 dpi (183 mm wide = 4,322 px); poster figures at 300 dpi at full print size.
- Identifier scan: no GSM accessions or CLL-map participant IDs in any PDF, SVG, caption or aggregate source-data file. Private source data are written without sample IDs.

## 3. Visual inspection (done for each figure after every revision)

Fixed during inspection (including the regenerated Fig. 3c and poster P6, both inspected after rendering): label/plot overlaps in Fig. 1b–c, 2b, 2d, 3a–b, 4c–d and 5c; a clipped risk-table header; panel-letter collisions; a missing glyph (◆) replaced with real legend markers; heatmap colour scale dominated by cross-cohort platform offsets (display now uses within-cohort row z-scores, documented); hyphen vs minus signs in numeric labels.

Remaining known issues (none blocking):
- AUC and Brier panels (4a–b) show point estimates only, because no intervals were archived. This is stated on the panel.
- In Fig. 2c the low-risk KM curve drops to 0 at 5.4 years because one patient remained at risk. This is stated in the caption and was not truncated.

## 4. Scientific-integrity checks

- Fully nested (E04) and historical post-selection estimates are not shown as equivalent; only E04 appears as "fully nested".
- Fold SD and bootstrap CI are drawn with different markers and explained in the legend and caption.
- The primary incremental gain is shown with its zero-crossing CI and labelled inconclusive. No significance stars are used.
- Overprediction of absolute risk is shown directly (Fig. 4c; poster P4).
- Coefficient signs are described as model associations, not causal or protective biology.
- The heatmap ordering is stated to be by the model's risk score, not unsupervised discovery.
- Fig. 5 trajectories are labelled conceptual, and cross-disease application is marked "not validated".

## 5. Reference figures

The Nature figure-preparation specifications were applied (183 mm width, 5–7 pt text, 8 pt bold lowercase labels, Arial/Helvetica, embedded TrueType, no coloured text for labels, editable vectors). The reference articles' figure images could not be viewed from this environment, because the page fetcher returns text only and nature.com is blocked from the shell. Design conventions came from their text and Extended Data legends (annotation tracks, KM with risk tables, point-and-interval comparisons, calibration plots). No published artwork or data was copied.

## 6. HOSA poster area budget

At print size the five main poster images (P1 20.8×8.2, P2 15×11, P3 18×8.5, P4 19×9.5, P5 20×8 in) total about 830 in², or 48% of a 48×36 in poster. That leaves little room for the required text at 24 pt or larger. Recommendation: use 3–4 images (P2, P3, P4 plus P1 or P5), or redraw P1/P5 as text boxes. P6 (Study B KM, 15 × 11 in) is an optional swap for P3 or P4. It is not an extra image. Do not shrink any image below 100%, because its smallest text would fall under 24 pt.
