
#set page(width: 48in, height: 36in, margin: 0in, fill: rgb("#FAFAF8"))
#set text(font: "Liberation Sans", size: 25pt, fill: rgb("#25323A"), lang: "en", hyphenate: false)
#set par(leading: 0.48em, spacing: 0.62em, justify: false)
#let ink = rgb("#25323A")
#let deep = rgb("#172E3B")
#let teal = rgb("#48716F")
#let muted = rgb("#59666D")
#let rule = rgb("#C5CDCE")
#let at(x, y, w, body) = place(top + left, dx: x * 1in, dy: y * 1in, block(width: w * 1in, body))
#let hd(t, size: 50pt) = block(above: 0pt, below: 0.45em)[#text(font: "Gelasio", size: size, fill: deep, weight: "regular")[#t]]
#let tick() = block(above: 0pt, below: 0.28in, line(length: 1.1in, stroke: 3pt + teal))
#let sub(t) = text(weight: "bold", fill: teal)[#t]
#let cap(t) = block(above: 0.16in)[#text(size: 22pt, style: "italic", fill: muted)[#t]]

#place(top + left, dx: 1.0in, dy: 0.8in, block(width: 28.5in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "hdr.0.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(font: "Gelasio", size: 132pt, fill: deep)[Beyond Diagnosis]]
#block(above: 0.72in, below: 0in)[#context [#metadata((id: "hdr.1.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#block(width: 27.5in)[#set par(leading: 0.32em)
#text(font: "Gelasio", size: 50pt, fill: ink)[A Molecular-Clinical Framework for Disease Prognosis, #linebreak()Evaluated in Chronic Lymphocytic Leukemia]]]
#block(above: 0.5in, below: 0in)[#context [#metadata((id: "hdr.2.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 32pt, weight: "bold")[Aarav Mehta and Aarin Mehta]]
#block(above: 0.14in, below: 0in)[#context [#metadata((id: "hdr.3.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 28pt, fill: muted)[Secondary Division · HOSA Chapter #box(fill: rgb("#FDE2D3"), outset: (y: 4pt), inset: (x: 4pt))[#text(fill: rgb("#A33A00"))[\#00000]] · Dulles High School · Texas HOSA]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "hdr.4.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 31.05in, dy: 0.95in, block(width: 15.95in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "q.0.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 29pt)[Patients with the same diagnosis can follow markedly different disease trajectories. In chronic lymphocytic leukemia (CLL), many people with inactive disease are monitored for years without treatment, and when their disease will progress is uncertain.]]
#block(above: 0.55in, below: 0in)[#context [#metadata((id: "q.1.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(font: "Gelasio", size: 46pt, fill: teal)[Research Question]]
#block(above: 0.3in, below: 0in)[#context [#metadata((id: "q.2.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(font: "Gelasio", size: 34pt, fill: deep)[#set par(leading: 0.38em)
In previously untreated patients with CLL, does adding gene-expression information to clinical predictors (age and IGHV mutation status) improve prognostic discrimination in an independent, held-out cohort?]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "q.3.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 1.0in, dy: 6.85in, block(width: 12.0in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "left.0.head", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#line(length: 1.1in, stroke: 3pt + teal)
#v(0.12in)
#text(font: "Gelasio", size: 52pt, fill: deep)[Abstract]
#v(0.26in)]
#block(above: 0in, below: 0in)[#context [#metadata((id: "left.1.leadparas", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 25pt)[#text(weight: "bold")[Purpose.] People with CLL who share a diagnosis progress at very different rates. This retrospective study asked whether gene expression improves prognosis in CLL, the test case for a disease-adaptable molecular-clinical framework.

#text(weight: "bold")[Design.] Study A re-evaluated a pre-existing 30-gene microarray model for time to treatment (development n = 130; external n = 70) and re-tested its gene-discovery procedure with fully nested cross-validation (2026). Study B refitted 29 genes on public RNA-sequencing data (n = 253) and compared clinical, molecular and combined models for failure-free survival (FFS) in a held-out cohort (n = 98).

#text(weight: "bold")[Results.] The locked Study A model stratified external samples (C-index 0.720; HR 3.95). In Study B the combined model ranked risk best (C-index 0.733 vs 0.706 clinical-only), but the paired gain (+0.027; 95% CI −0.028 to +0.087) was inconclusive, and 3-year risk was overestimated (43.0% predicted vs 30.1% observed).

#text(weight: "bold")[Conclusions.] Gene expression carried prognostic information in CLL. Added value beyond age and IGHV, and calibrated absolute risk, need larger independent validation before clinical use.]]
#block(above: 0.45in, below: 0in)[#context [#metadata((id: "left.2.head", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#line(length: 1.1in, stroke: 3pt + teal)
#v(0.12in)
#text(font: "Gelasio", size: 52pt, fill: deep)[Methods]
#v(0.26in)]
#block(above: 0in, below: 0in)[#context [#metadata((id: "left.3.leadparas", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 25pt)[#text(weight: "bold", fill: teal)[Population and data collection.] Previously collected, de-identified public data from untreated patients with CLL (cohorts in Figure 1); no patients were recruited. Study B used CLL-map RNA-sequencing with age, IGHV status and FFS; NHLBI (n = 10) was descriptive only.

#text(weight: "bold", fill: teal)[Model development and analysis.] Ridge (L2-penalized) Cox proportional-hazards regression in Python. Gene ranking, scaling and tuning used training data only.

#text(weight: "bold", fill: teal)[Validation and uncertainty.] Models were locked, then scored once on separate data: Harrell's C-index (5,000 bootstrap resamples) and paired differences; Kaplan–Meier, log-rank tests and hazard ratios at the development-median threshold; censoring-adjusted 3-year AUC, Brier score and calibration.

#text(weight: "bold", fill: teal)[Data sharing.] Code, aggregate results and documentation are archived in a version-controlled GitHub repository; patient-level data stay in their original public sources and are not redistributed.

#text(weight: "bold", fill: teal)[Potential errors and biases.] Retrospective cohorts; different platforms, endpoints and sites; possible sample-composition and sex confounding; a two-factor clinical comparator; modest held-out sample sizes.]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "left.4.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 1.0in, dy: 24.95in, block(width: 12.0in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "fig1.0.fig", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#image("/home/claude/cll-ttft-transcriptomic-survival-model/phase8/figures/F1_design.svg", width: 11.6in)
#block(above: 0.12in)[#text(size: 22pt, style: "italic", fill: muted)[Figure 1. Study design. Two separate investigations with different platforms, endpoints and cohorts; sample counts are not pooled.]]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "fig1.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 14.0in, dy: 6.85in, block(width: 20.0in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "res.0.head", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#line(length: 1.1in, stroke: 3pt + teal)
#v(0.12in)
#text(font: "Gelasio", size: 52pt, fill: deep)[Results]
#v(0.26in)]
#block(above: 0in, below: 0in)[#context [#metadata((id: "res.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 14.0in, dy: 8.85in, block(width: 20.0in)[
#block(above: 0in, below: 0.2in)[#context [#metadata((id: "resA_h.0.subhead", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 30pt, weight: "bold", fill: deep)[Study A · Locked 30-gene model, time to treatment] #h(0.25in) #text(size: 24pt, style: "italic", weight: "regular", fill: teal)[Pre-existing model; nested re-test 2026–27]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "resA_h.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 14.0in, dy: 9.75in, block(width: 12.4in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "resA_fig.0.fig", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#image("/home/claude/cll-ttft-transcriptomic-survival-model/phase8/figures/F2_studyA_KM.svg", width: 12.4in)
#block(above: 0.12in)[#text(size: 22pt, style: "italic", fill: muted)[Figure 2. External treatment-time evaluation. The locked model separated 70 external samples into groups with distinct time-to-treatment curves (HR 3.95, P = 0.001). Bands: 95% CI; ticks: censored.]]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "resA_fig.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 26.95in, dy: 9.9in, block(width: 7.05in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "resA_txt.0.paras", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 26pt)[Applied once without refitting, the frozen model ranked external samples by treatment risk better than chance (C-index 0.720; 95% CI 0.620–0.814).

Samples above the development-median score (n = 42) had a higher instantaneous treatment rate than those below it (n = 28): HR 3.95 (95% CI 1.63–9.57), log-rank P = 0.001.

Repeating the full gene-discovery procedure inside nested cross-validation (2026) gave a more conservative internal estimate: 0.672 ± 0.058 across five folds.]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "resA_txt.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 14.0in, dy: 21.05in, block(width: 20.0in)[
#block(above: 0in, below: 0.2in)[#context [#metadata((id: "resB_h.0.subhead", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 30pt, weight: "bold", fill: deep)[Study B · Clinical-genomic integration, failure-free survival] #h(0.25in) #text(size: 24pt, style: "italic", weight: "regular", fill: teal)[New 2026–27 analysis]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "resB_h.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 14.0in, dy: 21.95in, block(width: 7.05in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "resB_txt.0.paras", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 26pt)[All three models ranked held-out patients better than chance. Adding 29 genes to age and IGHV gave the highest C-index (0.733 vs 0.706).

The paired gain, +0.027 (95% CI −0.028 to +0.087), includes zero: added value was _not_ demonstrated.

The combined score still separated FFS: high vs low risk HR 5.00 (95% CI 2.39–10.47), P = 2.5 × 10#super[−6].]]
#block(above: 0.4in, below: 0in, fill: rgb("#EEF2F1"), inset: (x: 0.28in, y: 0.24in), width: 100%)[#context [#metadata((id: "resB_txt.1.glossbox", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 25pt, weight: "bold", fill: deep)[Reading the statistics]
#v(0.08in)
#text(size: 24pt)[#grid(columns: 1, column-gutter: 0.5in, row-gutter: 0.14in, [#text(weight: "bold")[C-index:] probability that, of two comparable patients, the one with the earlier event had the higher predicted risk (0.5 = chance, 1 = perfect ranking)], [#text(weight: "bold")[Hazard ratio:] ratio of instantaneous event rates between risk groups], [#text(weight: "bold")[Calibration:] agreement between predicted and observed event probabilities], [#text(weight: "bold")[Held-out / external:] data not used to build the model])]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "resB_txt.2.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 21.6in, dy: 21.85in, block(width: 12.4in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "resB_fig.0.fig", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#image("/home/claude/cll-ttft-transcriptomic-survival-model/phase8/figures/F3_studyB_cindex.svg", width: 12.4in)
#block(above: 0.12in)[#text(size: 22pt, style: "italic", fill: muted)[Figure 3. Held-out clinical-genomic comparison (DFCI, n = 98). The combined model had the highest C-index, but the paired 95% CI for its gain includes no improvement.]]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "resB_fig.1.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 35.0in, dy: 6.85in, block(width: 12.0in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "right.0.head", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#line(length: 1.1in, stroke: 3pt + teal)
#v(0.12in)
#text(font: "Gelasio", size: 52pt, fill: deep)[Conclusions]
#v(0.26in)]
#block(above: 0in, below: 0in)[#context [#metadata((id: "right.1.paras", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 25pt)[*Answer to the question:* adding gene expression to age and IGHV produced a small, statistically inconclusive improvement in held-out discrimination.

Gene expression nonetheless carried prognostic signal: a locked 30-gene model stratified treatment risk externally, and the combined RNA-seq score separated failure-free survival.

Predicted 3-year risks exceeded observed risks, so the model cannot yet estimate an individual patient's risk.]]
#block(above: 0.2in, below: 0in)[#context [#metadata((id: "right.2.fig", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#image("/home/claude/cll-ttft-transcriptomic-survival-model/phase8/figures/F4_calibration.svg", width: 11.6in)
#block(above: 0.12in)[#text(size: 22pt, style: "italic", fill: muted)[Figure 4. Clinical reliability. Mean predicted 3-year event risk was 43.0% vs 30.1% observed. Overestimated risk could lead to unnecessary worry or visits, so recalibration is needed before clinical use.]]]
#block(above: 0.3in, below: 0.2in)[#context [#metadata((id: "right.3.subhead", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 30pt, weight: "bold", fill: deep)[Community relevance]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "right.4.paras", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 25pt)[Harris and Fort Bend counties average about 710 new leukemia diagnoses each year (all leukemia types, 2019–2023; not CLL-specific). Houston-area patients with CLL, many monitored for years before treatment, and their families live with this uncertainty. Better-calibrated estimates could eventually support counseling and follow-up planning. This study used public data, not local patient records.]]
#block(above: 0.3in, below: 0.2in)[#context [#metadata((id: "right.5.subhead", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 30pt, weight: "bold", fill: deep)[Beyond CLL]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "right.6.paras", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 25pt)[The transferable element is the method, not the CLL genes. Follicular lymphoma or localized prostate cancer under active surveillance would each need new data, features, endpoints, validation and calibration. Next in CLL: comparison with full clinical scores (CLL-IPI, IPS-E) and recalibration.]]
#block(above: 0.2in, below: 0in)[#context [#metadata((id: "right.7.fig", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#image("/home/claude/cll-ttft-transcriptomic-survival-model/phase8/figures/F5_framework.svg", width: 11.6in)
#block(above: 0.12in)[#text(size: 22pt, style: "italic", fill: muted)[Figure 5. Adapting the method, not the gene signature. Only CLL has been tested; each new disease requires its own data and validation.]]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "right.8.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 1.0in, dy: 32.25in, block(width: 29.6in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "refs.0.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(font: "Gelasio", size: 36pt, fill: deep)[References]]
#block(above: 0.12in, below: 0in)[#context [#metadata((id: "refs.1.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 24pt)[#set par(hanging-indent: 0.4in, leading: 0.4em)
#grid(columns: 2, column-gutter: 0.6in, row-gutter: 0.14in, [Chuang, H.-Y., et al. (2012). Subnetwork-based analysis of chronic lymphocytic leukemia identifies pathways that associate with disease progression. _Blood, 120_(13), 2639–2649.], [Condoluci, A., et al. (2020). International prognostic score for asymptomatic early-stage chronic lymphocytic leukemia. _Blood, 135_(21), 1859–1869.], [Hallek, M., et al. (2018). iwCLL guidelines for diagnosis, indications for treatment, response assessment, and supportive management of CLL. _Blood, 131_(25), 2745–2760.], [Herold, T., et al. (2011). An eight-gene expression signature for the prediction of survival and time to treatment in chronic lymphocytic leukemia. _Leukemia, 25_(10), 1639–1645.], [Knisbacher, B. A., et al. (2022). Molecular map of chronic lymphocytic leukemia and its impact on outcome. _Nature Genetics, 54_(11), 1664–1674.], [National Cancer Institute & Centers for Disease Control and Prevention. (n.d.). _State Cancer Profiles: Incidence rates, leukemia, Texas counties, 2019–2023._ Retrieved November 2026.])]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "refs.2.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])

#place(top + left, dx: 31.2in, dy: 32.25in, block(width: 15.8in)[
#block(above: 0in, below: 0in)[#context [#metadata((id: "ack.0.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(font: "Gelasio", size: 36pt, fill: deep)[Acknowledgements]]
#block(above: 0.12in, below: 0in)[#context [#metadata((id: "ack.1.raw", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
#text(size: 24pt)[#set par(leading: 0.42em)
We thank the investigators who made the GEO (GSE39671, GSE22762) and CLL-map datasets publicly available, and #box(fill: rgb("#FDE2D3"), outset: (y: 4pt), inset: (x: 4pt))[#text(fill: rgb("#A33A00"))[HOSA advisor name]] for guidance. Analyses used open-source Python software. Study A's model was developed by A. Mehta before July 2026 and presented as a 2026 conference abstract. AI tools (Anthropic Claude; OpenAI ChatGPT) assisted with code review, figure preparation and editing; the authors reviewed and take responsibility for all content.]]
#block(above: 0in, below: 0in)[#context [#metadata((id: "ack.2.end", x: here().position().x / 1in, y: here().position().y / 1in))<m>]
]
])
#place(top + left, dx: 1in, dy: 6.4in, line(length: 46in, stroke: 1.2pt + rule))
#place(top + left, dx: 1in, dy: 31.95in, line(length: 46in, stroke: 1.2pt + rule))
#place(top + left, dx: 1in, dy: 35.45in)[#text(size: 14pt, fill: muted)[Draft for student and advisor review · highlighted placeholders must be resolved before submission]]
