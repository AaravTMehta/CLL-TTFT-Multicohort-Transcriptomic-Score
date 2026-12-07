# Writing playbook (Dec 6, 2026)

How we write the paper. It takes the writing craft that Nature, Science and Cell editors expect and applies it to
our real target, *Leukemia & Lymphoma* (L&L) Original Article. Read with `FRAMING.md` and `JOURNAL_REQUIREMENTS.md`.

## 0. The one thing to get right

We copy the **craft** of Nature/Science/Cell papers, not their **format**. L&L has its own limits (3,500-word main
text, 150-word unstructured abstract, Methods before Results; see `JOURNAL_REQUIREMENTS.md`). Do not add
Nature-only or Cell-only items (Highlights, eTOC blurb, graphical abstract, STAR Methods).

## 1. What the top journals require (checked Dec 6, 2026)

| | Nature Article | Science Research Article | Cell Article |
|---|---|---|---|
| Abstract | Summary paragraph, ~200 words, few numbers or abbreviations, "Here we show" | ≤125 words, one paragraph, no citations or abbreviations | "Summary", ≤150 words |
| Main text | ~2,500 words (6 pages, 4 display items) to ~4,300 (8 pages, 5–6 items) | ~3,000 words, 3–5 display items | <7,000 words incl. main legends |
| Methods | ≤3,000 words, after main text | Supplementary | STAR Methods, not counted |
| Extras | Extended Data ≤10 items | One-sentence summary (optional) | Highlights (3–4), eTOC blurb, graphical abstract |
| References | ≤50 in main text | ~50 | Not limited |

**Lesson that transfers:** all three write for a scientist outside the field: plain language, few abbreviations,
explained terms, and figure legends that open with a short title, then each panel, then statistics, with no
methods detail.

## 2. The craft rules

Main source: Mensh & Kording, "Ten simple rules for structuring papers", PLoS Comput Biol 2017
(doi 10.1371/journal.pcbi.1005619). Sentence rules from Gopen & Swan, "The science of scientific writing" (1990).

### Whole paper
1. **One central claim** (see `FRAMING.md` section 1).
2. **Context → content → conclusion** at every scale: paper, section, paragraph.
3. **No zig-zag.** Each topic lives in one place. Only the central claim is repeated.
4. **One word per idea.** Use the word table in `FRAMING.md` section 6.

### Abstract (broad → narrow → broad)
Field → specific gap → "We..." approach → key results with numbers and CIs → answer to the gap → why it matters.

### Introduction (4 short paragraphs, a funnel of gaps)
1. CLL varies widely in time to first treatment; prognosis guides follow-up and trials.
2. IGHV, genomic lesions and indices like CLL-IPI / IPS-E exist; expression signatures were proposed.
3. The gap: those signatures were built and tested within one cohort or platform; nobody measured how much carries
   across cohorts and platforms and how much they add beyond IGHV, genomics and expression subtypes.
4. "Here we..." — what we did and the headline answer.

### Results (each header is a claim)
- First paragraph: the overall approach in plain words.
- Every paragraph: question sentence → data → answer sentence.
- Figure titles state the conclusion; legends say how it was done.

### Discussion
1. What we found, in meaning.
2–5. One short paragraph per objection or limitation (`FRAMING.md` section 5).
6. What this changes and what the next cohort must include (IPS-E, stage, β2M).

### Sentences
- Old, linking information first; new, important information last.
- Keep the subject close to its verb. One idea per sentence.
- Every estimate gets a CI. Hedge to the strength of the evidence.

## 3. Results headers (draft)

1. Four public cohorts provide 535 untreated patients with time-to-first-treatment outcomes
2. Models were pre-registered, extended post hoc and locked before final testing
3. The transcriptomic score ranks time to first treatment in every held-out cohort
4. The score remains prognostic after adjustment for IGHV status, genomic lesions, age and sex
5. Added discrimination is small for a transported score and larger for a locally trained score
6. The signal reflects a broad IGHV-linked expression program rather than a specific gene list
7. A model trained on microarrays alone transfers poorly to RNA-seq
8. Pre-registered and post hoc models cannot be separated in the 31-patient test

## 4. Process and order

1. Lock figures and tables, each with a conclusion title (Tables 1–2, Figures 1–4).
2. Outline: one plain sentence per planned paragraph, within the word budget. Check the story before prose.
3. Draft: Results → Materials and methods (TRIPOD+AI items) → Introduction → Discussion → Abstract.
4. Revise in passes: structure, numbers, wording, length, outsider test.
5. Co-author review (two rounds) and a hostile-editor read of title, abstract, cover letter and Figure 1.
6. Submission package: cover letter, title page, required statements, figures at L&L resolution, supplement,
   TRIPOD+AI checklist.

Roles: Aarav writes the prose; Claude checks numbers against `results/`, flags overclaims, builds figures and
tables, and reviews as a hostile reviewer. Generative-AI use is declared as L&L requires.

## 5. Checklist for every section before it is called done

- [ ] Every number matches `results/` (via `MANUSCRIPT_MAP.md`) and has a CI where one exists
- [ ] No "predicts", "validated", "outperforms", "clinical tool", "platform-independent"
- [ ] Post hoc vs pre-registered stated wherever a model is named
- [ ] Each paragraph opens with its question and closes with its answer
- [ ] Abbreviations defined at first use; as few as possible
- [ ] No result that is not in a figure, table or supplement
- [ ] Section within its word budget
