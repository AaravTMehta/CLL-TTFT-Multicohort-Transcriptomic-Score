# Manuscript framing (Dec 6, 2026)

How the paper is pitched, so that every claim is one the data support and the obvious reviewer objections are
answered in the paper before they are asked. Numbers come from `results/` (see `MANUSCRIPT_MAP.md`).
Journal rules: see `JOURNAL_REQUIREMENTS.md` (3,500 words, 150-word unstructured abstract, single-anonymous review).
Writing method: see `WRITING_PLAYBOOK.md`.

## 1. The paper in one sentence

Transcriptomic information about time to first treatment in CLL is reproducible across four cohorts and two
platforms and stays independent of IGHV and genomic risk, but it is largely shared with known expression markers;
gains beyond those markers depend on having training data from the target setting.

This is a **transportability and added-value study**, not "a new clinical predictor". The score (Model 4) is the
instrument used to answer the question. The negative findings (LPL, random gene sets, expression clusters,
microarray-to-RNA-seq transfer) are results, not caveats.

## 2. Title — FINAL (Dec 6, 2026)

**"Prognostic value of a gene-expression score for time to first treatment in chronic lymphocytic leukemia: an
analysis of four public cohorts"**

Chosen to follow the pattern of recent Blood, JCO and L&L titles: "[what was measured] for [outcome] in [disease]:
[study design]". Sentence case. No abbreviations, no "predicts", no result claim in the title; IGHV/genomic
independence and the modest added value go in the abstract. L&L states no title-length limit.

Rejected: "A multicohort transcriptomic score predicts time to first treatment in chronic lymphocytic leukemia
independently of IGHV status and genomic risk" (uses "predicts", promises a new predictor) and "Transportability
and added value of transcriptomic prognosis ... : a four-cohort study" (jargon). The repository name does not need
to change. L&L review is single-anonymous, so the README carries the title.

## 3. Abstract draft (~210 words; MUST be cut to 150 words, one paragraph, written last)

Gene-expression signatures for time to first treatment (TTFT) in chronic lymphocytic leukemia (CLL) are rarely tested
across cohorts, platforms and established markers. We assembled four public cohorts (535 untreated patients, 280
treatments; two Affymetrix U133 Plus 2.0 and two CLL-map RNA-seq cohorts) and evaluated a penalized Cox
transcriptomic score by nested leave-one-cohort-out validation. Held-out C-indices were 0.64, 0.77, 0.71 and 0.79
(random-effects pooled 0.73, 95% CI 0.67–0.79; I² 76%). In CLL-map (n = 335), the held-out score remained prognostic
after IGHV status, 12 genomic lesions, age and sex (HR 1.73 per SD, 95% CI 1.39–2.16) and after the published CLL-map
expression clusters (HR 1.44, 1.13–1.83). Discrimination gains, however, were small: a score transported from other
cohorts added ΔC +0.010 (−0.003 to +0.023) beyond IGHV and expression clusters, whereas a score trained with
same-cohort patients in fully nested cross-validation added +0.046 (0.030–0.062). The single gene LPL reached C
0.63–0.78, random 1,000-gene sets performed similarly, and a model trained on microarrays alone transferred poorly to
RNA-seq (C 0.59). The locked model reached C 0.65 (0.49–0.80) in 31 separate patients. TTFT-related expression
information is reproducible across cohorts but largely shared with known markers; gains beyond them depend on
training data from the target setting.

## 4. Results, in this order

Word budget for the whole main text: Introduction ~450, Materials and methods ~1,100, Results ~1,350,
Discussion ~600 (total ≤ 3,500). Results sections average ~170 words each; displays carry the numbers.

| # | Section | Main display | Key numbers |
|---|---|---|---|
| 1 | Cohorts and endpoint definitions | Table 1 (time origin and its source, event, censoring, treatment status at sampling, follow-up) | 535 / 280; GSE22762 origin not stated by source |
| 2 | Study design and model history | Fig 1A: timeline — pre-registered Models 1–2 (OSF) → post hoc Models 3–4 → locked → tests. Fig 1B: nested leave-one-cohort-out scheme | Answers "forking paths" before it is asked |
| 3 | Cross-cohort performance, by cohort first | Fig 2: forest plot of held-out C, three evaluations labelled (nested procedure / locked specification refit / final weights, 31 patients) | 0.642 / 0.768 / 0.713 / 0.792; pooled 0.729, I² 76%, prediction interval ~0.46–0.99 |
| 4 | Independence from IGHV and genomics | Text + S-table; both IGHV subgroups together | HR 1.73 (1.39–2.16); M-CLL C 0.674, U-CLL 0.551 (exploratory) |
| 5 | Added value over the strongest comparators | **Table 2: transported vs nested, side by side**; rows IGHV, IGHV + clusters, IGHV + genomics, IGHV + genomics + clusters; LPL row | transported +0.010 beyond IGHV + clusters; nested +0.046 / +0.025; LPL pooled gain +0.038 (0.011–0.069) |
| 6 | What the signal is | Fig 3: random 1,000-gene null, LPL per cohort, IGHV-linked program, composition component | null percentiles 39th–99th; 41/50 top genes IGHV-linked |
| 7 | Limits of transfer | Fig 4: microarray-only → RNA-seq C 0.589; GSE39671 slope 0.32; without GSE22762; reference-dependent scaling 2.76 SD | the "where it fails" result |
| 8 | Pre-registered Models 1–2 | Short paragraph in Results (not only supplement) | Model 1 0.686, Model 2 0.715, Model 4 0.645 on the 31 patients (not separable); Model 4 vs Model 1 in held-out cohorts +0.119 (+0.077 to +0.166) |

Everything else (competing risk, Uno's C, cutoff sensitivity, published signatures, methylation, seed stability,
sex QC, training-only composition filter) goes to the supplement with one sentence each in Results.
L&L has no figure/table limit, so a fifth figure is allowed if it saves words; the word limit is the real constraint.

## 5. Answers to the objections reviewers will raise (put them in the Discussion)

1. **"What is new? Expression signatures for TTFT already exist."** Prior signatures were developed and tested
   within one cohort or one platform. This study measures how much of that information carries across cohorts and
   platforms, and how much it adds beyond IGHV, genomics, the CLL-map expression subtypes and a single gene, in
   held-out patients. The answer (reproducible, but mostly shared with known markers) is itself the contribution.
   Cite Herold 2011, Mosquera Orgueira, Knisbacher 2022, Chapaprieta 2025.
2. **"Why is the post hoc Model 4 the main model when pre-registered Model 1 did as well on the 31 patients?"**
   Model 1 was trained on one cohort; Model 4 was built for and evaluated across all four. In the held-out cohorts
   where both can be compared, Model 4 is better (+0.119, +0.077 to +0.166). The 31-patient test is too small to
   separate them (−0.041, −0.201 to +0.104). Report the pre-registered results in full.
3. **"Which added-value number is real?"** Both, for different situations. A centre using a score built elsewhere
   gets about +0.01 beyond IGHV and the expression clusters; a score trained with local data gets about +0.03 to
   +0.05. That gap is a finding about transportability.
4. **"No stage, β2-microglobulin, lymphocyte count or IPS-E."** Not in the public data. Say this plainly and make
   no claim of clinical superiority. IPS-E is the benchmark a future cohort must include.
5. **"If LPL or random gene sets do as well, why 1,000 genes?"** They nearly do; that is why the paper concludes
   the information is a broad, IGHV-linked program rather than a specific gene list. No clinical-assay claim.
6. **"Cross-platform claims?"** Only what was shown: held-out performance across a microarray and an RNA-seq
   platform when both are in training; poor transfer from microarray-only training (C 0.59).

With ~600 Discussion words, give each objection 2–3 sentences.

## 6. Words to use and avoid

| Use | Avoid |
|---|---|
| ranks / is associated with time to first treatment | predicts treatment need (clinically) |
| held-out cohort, nested leave-one-cohort-out | external validation (except for the 31-patient test, and then "same-study") |
| composition-filtered | composition-free |
| adds modestly / little beyond | outperforms, superior to |
| reproducible across cohorts | portable / platform-independent |
| research model | clinical tool, assay, ready for use |
| post hoc (Models 3–4), pre-registered (Models 1–2) | validated model |

## 7. Venue

Locked order (Dec 6, 2026): 1) *Leukemia & Lymphoma* Original Article (subscription route, no fees),
2) *European Journal of Haematology*, 3) *Annals of Hematology*, 4) *PLOS ONE* only with approved fee assistance.
One journal at a time; always the non-open-access route at hybrid journals. L&L review is single-anonymous: no
repository anonymization needed. Choose online-only colour figures (print colour costs £300 per figure).
