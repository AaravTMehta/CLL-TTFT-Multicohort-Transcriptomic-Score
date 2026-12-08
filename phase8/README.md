# Phase 8 — HOSA Research Poster (48 × 36 in)

**Status: draft for student and advisor review, not submission-ready.** Highlighted placeholders and the decisions in `quality_control/COMPLIANCE_AND_RUBRIC.md` §1 are still open.

## Deliverables
| # | Item | File |
|---|---|---|
| 1 | Three design concepts (full-size PDF + previews) | `concepts/concept_{A,B,C}_strict.pdf`, `concepts/previews/` |
| 2 | Refined editable poster master | `final/poster_strict_editable.pptx` (PowerPoint, native text, vector SVG figures); `final/poster_strict.typ` (source of the authoritative PDF) |
| 3 | Full-size single-page submission PDF (strict, 5 images) | `final/poster_strict.pdf` |
| 4 | High-resolution preview | `final/previews/poster_strict_preview_100dpi.png` |
| 5 | Section crops | `final/previews/section_*.png` |
| 6 | Conservative five-image version | = items 2–3 (strict) |
| 7 | Composite-rich version (pending advisor approval) | `final/poster_composite.pdf`, `final/poster_composite_editable.pptx` |
| 8 | Poster text, editable | `content/poster_text.docx` / `.md` (generated from `content/content.py`) |
| 9 | Figure source and placement manifest | `MANIFEST.md` |
| 10 | Rubric coverage matrix + compliance checklist + concept scores | `quality_control/COMPLIANCE_AND_RUBRIC.md` |
| 11 | QC report + automated audit | `quality_control/QC_REPORT.md`, `audit.py`, `audit_report.json` |
| 12 | Source and reference verification | `references/REFERENCE_VERIFICATION.md` |
| 13 | AI assistance and student review record | `AI_ASSISTANCE_AND_REVIEW.md` |
| — | Print-scale readability test (print at 100%) | `final/print_scale_test_letter_100pct.pdf` |

## Rebuild
```
pip install typst python-pptx matplotlib lifelines pandas numpy pillow lxml
export CLL_PRIVATE=/path/to/private_inputs      # same private archive as Phase 7 (needed for figures)
cd phase8/source
python poster_figs.py          # figures at print size from the verified data layer
python concepts.py A B C       # concept previews
python final.py                # strict + composite PDFs and layout coordinates
python build_pptx.py           # editable PowerPoint masters
python export_previews.py      # previews, crops, print test
python export_text.py          # poster text (md, docx)
python ../quality_control/audit.py
```
To edit text, change `content/content.py` and rebuild: the audit re-checks every number. For the submission export, call `build(variant, draft=False)` in `final.py` to drop the draft line, after the placeholders are filled.

Fonts: the PDF embeds Gelasio (Georgia metrics) and Liberation Sans (Arial metrics). The PPTX specifies Georgia and Arial, so line breaks should match on Windows and macOS.

Data handling: no patient-level data, predictions or identifiers are in this folder. Figures that need private inputs read them from `CLL_PRIVATE` at build time.

## November 26, 2026 — template-first revision

The initial Claude scientific-editorial draft is retained as a historical design and QC baseline, not the current preferred layout. The student requested a centered navy title banner, visible section borders, a consistent grid, teal accents, and five reserved figure/caption spaces. The new blank 48 × 36 inch PowerPoint template is the working design; the students will populate sections individually and re-run scientific, rubric, image-count and print-readability checks. No scientific results or models changed. Phase 8 remains in progress.

Template files are preserved in the private CLL Authoritative Research Archive on Google Drive (PowerPoint, PDF and PNG preview). They are not distributed through this repository. Previous draft files remain intact. Student/advisor verification and disclosure remain required before submission.
