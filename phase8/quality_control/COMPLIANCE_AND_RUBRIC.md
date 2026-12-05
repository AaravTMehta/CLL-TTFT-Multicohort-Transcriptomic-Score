# Phase 8 — HOSA compliance checklist, rubric coverage and honest self-score

Status as of 2026-11-26: **DRAFT, NOT SUBMISSION-READY.** The blockers are listed in §1.

Source note: these requirements come from the Phase 6 positioning document and the project plan. Both were compiled from the official September 2026 guideline (hosa.org/wp-content/uploads/2026/08/Research-Poster-26-27.pdf), alongside the Phase 8 brief. The official PDF could not be reopened in this session: the fetch needed an approval nobody answered. The rating-sheet "Excellent" descriptors below are therefore paraphrased, not verbatim. **Before you submit, check every row against the official PDF (pages 2–4 and 7–8).**

## 1. Submission blockers (must be resolved by students/advisor)

| # | Blocker | Where it appears | Owner |
|---|---|---|---|
| 1 | HOSA chapter number is still a placeholder (`#00000`, highlighted) | Title block | Advisor |
| 2 | Advisor name is a placeholder (highlighted) | Acknowledgements | Students |
| 3 | **Research-window eligibility:** the work must be conducted July 1, 2026–May 15, 2027. The Study A model predates July 2026 and was published as a 2026 abstract. The poster labels it "pre-existing" and puts the new 2026–27 work first (nested re-test, all of Study B). The advisor must confirm this framing is acceptable. | Fig. 1, Results headings, Acknowledgements | Advisor |
| 4 | **Team-contribution wording:** the poster credits Study A's model to A. Mehta alone. Aarin Mehta's actual role in the 2026–27 analyses has not been verified. Confirm it and adjust the Acknowledgements and the spoken presentation. | Acknowledgements | Students |
| 5 | **Local-community research question:** the rubric expects a question meaningful to the local community. The question is CLL-specific and links to Houston only through the Community relevance section, which uses all-leukemia burden data. Judge whether this is strong enough (see the A1 score). | Header, right column | Students/advisor |
| 6 | **AI-assistance disclosure:** confirm that the wording meets current HOSA and school rules. | Acknowledgements | Advisor |
| 7 | **Image count:** strict = 5 single-plot images. Composite = 5 files, 2 of which contain two plots. Use the composite only if the advisor confirms a multi-panel file counts as one image. | Both PDFs | Advisor |
| 8 | Prior-abstract disclosure: confirm whether the 2026 conference abstract should also be listed in the References (it is mentioned in the Acknowledgements). | Acknowledgements | Students |
| 9 | Remove the 14 pt draft line at the bottom edge before export (`final.py build(..., draft=False)`) | Bottom margin | Students |

## 2. Physical and digital compliance (automated where possible)

| Requirement | Status | Evidence |
|---|---|---|
| 48 × 36 in, landscape | PASS | `pdfinfo`: 3456 × 2592 pt |
| Single-page PDF | PASS | Pages: 1 |
| Digitally designed | PASS | Typst vector layout; editable PPTX |
| 2–5 images | PASS (strict 5; composite 5 files) | `audit_report.json` image_count |
| Title ≥ 65 pt | PASS (132 pt) | `final.py` |
| Section headings ≥ 48 pt | PASS (52 pt main; footer headings 36 pt; see note) | `final.py` |
| Body ≥ 24 pt | PASS (25–26 pt body; references, acknowledgements, glossary and figure text all ≥ 24 pt) | `final.py`, `audit_report.json` |
| Captions ≥ 18 pt, italic | PASS (22 pt italic) | `final.py` |
| Left-aligned text, high contrast, muted background | PASS (#25323A on #FAFAF8) | design |
| Self-contained, no external links needed | PASS (no URLs or QR code) | poster text |
| Required sections present and labeled | PASS: Research Question, Abstract, Methods, Results, Conclusions, References, Acknowledgements | `poster_text.md` |
| Title block: names, division, chapter, school, chartered association | PARTIAL (chapter number pending) | header |
| Title ≤ 100 words | PASS (31) | word counts |
| Word guidance (≈250 / 200 / 200 / 200 / 100) | PASS except references (129 vs ≈100) | `poster_text.md` |
| Fonts embedded, text live (not flattened) | PASS | `pdffonts`; `pdftotext` extracts 1,341 words |
| No patient identifiers | PASS | aggregate figures only; audit identifier scan (Phase 7) |
| Draft marker / placeholders removed | **FAIL (intentional in draft)** | §1 |

Note: the References and Acknowledgements headings are 36 pt. They sit in a footer band and are visually subordinate by design. If the advisor reads the 48 pt suggestion as covering *all* section headings, raise them to 48 pt; the footer has room.

## 3. Rubric coverage matrix (Round One, 95 points)

| Criterion (pts) | What the Excellent level asks for (paraphrased) | Where on the poster | Self-score | What could prevent full marks |
|---|---|---|---|---|
| A1 Research Question (10) | Clearly stated, health-related, specific, testable, relevant to the local community | Header, top right, labeled "Research Question"; local link in Community relevance | **7** | The question is CLL-specific and tested on public non-local cohorts; local relevance relies on all-leukemia county counts |
| B1 Title (5) | Title, names, division, chapter #, school, chartered association | Header | **4** | Chapter number missing until confirmed (5 once filled) |
| B2 References (5) | Correctly formatted (APA), relevant, cited | Footer, 2/3 width | **4** | 129 words vs ≈100 suggested; "et al." short forms; State Cancer Profiles entry has no URL (fine on a poster, but some judges expect one) |
| B3 Acknowledgement (5) | Appropriate recognition of help received | Footer, 1/3 width | **4** | Advisor name placeholder; contribution wording unconfirmed |
| B4 Abstract (10) | Purpose, design, findings, conclusions; concise | Left column | **9** | Dense at 25 pt; some judges may want one plain-language sentence on why prognosis matters to patients |
| B5 Method (10) | Population, data collection, analysis, data sharing, errors and biases | Left column: five labeled subheads plus Fig. 1 | **9** | Technical terms (Ridge Cox, IPCW) are only partly explained; the glossary covers the outcome metrics |
| B6 Results (10) | Clear findings with interpretation, supported by images | Center column, Study A / Study B, Figs 2–3, glossary | **9** | Study B Kaplan–Meier curves are only in the composite/P6 option; the HR is stated in the text |
| B7 Conclusions (10) | Answers the question, significance, limitations, local and future relevance | Right column: Conclusions, Fig. 4, Community relevance, Beyond CLL, Fig. 5 | **9** | Only one sentence on limitations of the comparator (full CLL-IPI/IPS-E not compared) |
| B8 Images (10) | 2–5 relevant, accurate, captioned images that add value | Figs 1–5 | **9** | Fig. 5 is conceptual; strict judges may count the glossary panel as a graphic (it is text) |
| C1 Artistic Design (10) | Exceptional, balanced, visually pleasing, original | Whole poster | **7** | Restrained editorial style; text density is high for a 3-ft poster; there is little visual "hero" moment beyond the title |
| C2 Appearance and Organization (10) | Neat, logical, error-free, easy to follow | Whole poster | **8** | Long reading load (~1,340 words); the composite version is slightly busier |
| **Total** | | | **79 / 95 (draft)**, about **84** once blockers 1, 2, 4 and the reference trim are resolved | |

This score is a deliberately conservative self-assessment, not a prediction of judges' scores.

## 4. Concept comparison (all three rendered at full size: concepts/previews)

| | A · Scientific editorial | B · Results-led | C · Clinical narrative |
|---|---|---|---|
| All required sections, same content | Yes | Yes | Yes (references and acknowledgements compressed) |
| Figures at native print size (text ≥ 24 pt) | **Yes (all five)** | No: lower-band figures at 86% (≈21 pt) | No: figures at 72–75% (≈18 pt) |
| Smallest body/footer text | 22 pt captions; 24 pt references | 18 pt references, 20 pt community text | 16–17 pt footer |
| Research Question visibility | High (top right, serif 34 pt) | High (dark panel) | Very high (full-width band) |
| Reading path | Classic 3-column left → center → right; results dominant | Results first at eye level; methods pushed low | Strong top-to-bottom story |
| Risks | Text density | Dark RQ panel reads as a "card"; footer too small | Tagline ("Same diagnosis. Different futures.") reads as marketing; text sizes fail the 24 pt target |
| Estimated Round One score | **79 (draft)** | ~74 | ~71 |
| Decision | **Selected and refined** | Not selected | Not selected; the narrative idea (problem → evidence → meaning) is kept in A's header and reading order |
