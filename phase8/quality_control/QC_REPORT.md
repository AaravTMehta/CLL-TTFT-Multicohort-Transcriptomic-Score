# Phase 8 quality-control report

Run `python quality_control/audit.py`. It exits with an error on any failure, and the result is written to `audit_report.json`. Last run: **no failures**.

## Scientific audit
- **Numbers:** 27 poster claims are matched to values recomputed or verified by the Phase 7 data layer. That layer asserts each one against the Phase 4 freeze: cohort sizes, events, C-indices and CIs, HRs and CIs, both P values, paired ΔC and its CI, 3-year predicted and observed risk, bootstrap count and local burden. Every one is present and matches.
- **Numbers outside the checklist** were reviewed by hand. They are: 0.5 (chance C-index), 1 (perfect ranking), 2019/2023/2026 (dates), 29/30 (gene counts), 3 (years), 30%/43% (rounded calibration values in Fig. 4's key), 52/46/9 (optional P6 caption) and figure numbers. All are correct.
- **Derived counts re-checked from patient-level predictions** (private, not committed): Study B high 52 with 35 events, low 46 with 9 events; 3-year AUC 0.812 and Brier 0.174.
- **Wording scan:** no superiority, causal, "protective gene", novelty, readiness, partnership, MD Anderson or "time to first treatment from diagnosis" wording.
- **Required qualifiers present:** inconclusive gain; CI includes zero; overestimation; all leukemia types and not CLL-specific; public data, not local records; method, not genes; age + IGHV comparator; FFS defined; Study A endpoint; AI disclosure; prior-work disclosure.
- **Study separation:** Study A is labeled "pre-existing; nested re-test 2026–27" and Study B "New 2026–27 analysis". Cohort counts are never summed. Fig. 1 says the counts are not pooled.
- **No model fitting or tuning in Phase 8.** Figures are redrawn from the verified Phase 7 data layer. The freeze and the September model are untouched.

## Design audit (visual inspection of full poster and section crops)
Fixed during inspection:
- figure white backgrounds on the warm-white page (now transparent)
- header spacing (title descenders); research question crowding
- Methods text overrunning Figure 1; the right column overrunning the footer
- Figure 1 caption touching the footer rule
- clipped "No. at risk" labels; clipped y labels and bracket text in Fig. 3
- Fig. 3 composite Δ-panel tick and label clipping
- calibration-plot label collisions
- mixed P-value precision (now P = 0.001 throughout Study A)
- the calibration consequence was missing from the final layout (now in the Fig. 4 caption)

Accepted:
- **Text density:** ~1,340 words is on the heavy side for a 48 × 36 poster.
- **Body text is 25–26 pt**, which meets HOSA's 24 pt minimum but sits below the brief's 28–34 pt preference. Reaching 28 pt would need roughly a 15% cut in words.

## Readability audit
- **From a distance:** the title (132 pt), Research Question (34 pt serif), section headings (52 pt), Study A/B headings (30 pt bold) and the two dominant figures can be identified in the 30-dpi full-poster render.
- **Close up:** all figure text is ≥ 24 pt at print size (measured; see `audit_report.json`); captions are 22 pt.
- **Physical check still to do:** print `final/print_scale_test_letter_100pct.pdf` at **100% / actual size** on US Letter. It shows the Study A results area at true poster scale. Stand 3 ft away and confirm the axis labels, risk table and body text are readable.

## Technical audit
- **PDF:** 48 × 36 in, 1 page; fonts Gelasio (metric-compatible with Georgia) and Liberation Sans (metric-compatible with Arial), all embedded; text extractable; figures are vector SVG.
- **PPTX:** native text boxes in Georgia and Arial; vector SVG figures with 300-dpi PNG fallback; passes the OOXML validator; LibreOffice render matches the PDF layout.
- **Known PPTX difference:** PowerPoint line spacing differs slightly from Typst. Small spacing differences of up to about 0.1 in may appear, particularly in the glossary panel and above Figure 4. **The PDF is the authoritative submission file.** If you edit in PowerPoint, re-export the PDF and inspect it.
- **Image resolution:** vector in the PDF and SVG; PNG fallbacks at 300 dpi at placed size.
