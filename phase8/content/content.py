"""Single source of truth for all poster text (Phase 8).

Strings use a minimal markup shared by the Typst and PowerPoint builders:
  _text_        italic
  *text*        bold
  ^{text}       superscript
Every number is checked against the Phase 4 freeze by ../quality_control/audit.py.
PLACEHOLDERS (submission blockers) are wrapped in [[double brackets]].
"""

TITLE = "Beyond Diagnosis"
SUBTITLE = "A Molecular-Clinical Framework for Disease Prognosis, Evaluated in Chronic Lymphocytic Leukemia"
AUTHORS = "Aarav Mehta and Aarin Mehta"
AFFIL = "Secondary Division · HOSA Chapter [[#00000]] · Dulles High School · Texas HOSA"

HOOK = ("Patients with the same diagnosis can follow markedly different disease trajectories. "
        "In chronic lymphocytic leukemia (CLL), many people with inactive disease are monitored for years "
        "without treatment, and when their disease will progress is uncertain.")

QUESTION = ("In previously untreated patients with CLL, does adding gene-expression information to clinical "
            "predictors (age and IGHV mutation status) improve prognostic discrimination in an independent, "
            "held-out cohort?")

LOCAL = ("Harris and Fort Bend counties average about 710 new leukemia diagnoses each year "
         "(all leukemia types, 2019–2023).")

ABSTRACT = [
    ("Purpose.", "People with CLL who share a diagnosis progress at very different rates. This retrospective study "
     "asked whether gene expression improves prognosis in CLL, the test case for a disease-adaptable "
     "molecular-clinical framework."),
    ("Design.", "Study A re-evaluated a pre-existing 30-gene microarray model for time to treatment (development "
     "n = 130; external n = 70) and re-tested its gene-discovery procedure with fully nested cross-validation "
     "(2026). Study B refitted 29 genes on public RNA-sequencing data (n = 253) and compared clinical, molecular "
     "and combined models for failure-free survival (FFS) in a held-out cohort (n = 98)."),
    ("Results.", "The locked Study A model stratified external samples (C-index 0.720; HR 3.95). In Study B the "
     "combined model ranked risk best (C-index 0.733 vs 0.706 clinical-only), but the paired gain (+0.027; "
     "95% CI −0.028 to +0.087) was inconclusive, and 3-year risk was overestimated (43.0% predicted vs 30.1% "
     "observed)."),
    ("Conclusions.", "Gene expression carried prognostic information in CLL. Added value beyond age and IGHV, "
     "and calibrated absolute risk, need larger independent validation before clinical use."),
]

METHODS = [
    ("Population and data collection",
     "Previously collected, de-identified public data from untreated patients with CLL (cohorts in Figure 1); "
     "no patients were recruited. Study B used CLL-map RNA-sequencing with age, IGHV status and FFS; NHLBI "
     "(n = 10) was descriptive only."),
    ("Model development and analysis",
     "Ridge (L2-penalized) Cox proportional-hazards regression in Python. Gene ranking, scaling and tuning used "
     "training data only."),
    ("Validation and uncertainty",
     "Models were locked, then scored once on separate data: Harrell's C-index (5,000 bootstrap resamples) and "
     "paired differences; Kaplan–Meier, log-rank tests and hazard ratios at the development-median threshold; "
     "censoring-adjusted 3-year AUC, Brier score and calibration."),
    ("Data sharing",
     "Code, aggregate results and documentation are archived in a version-controlled GitHub repository; "
     "patient-level data stay in their original public sources and are not redistributed."),
    ("Potential errors and biases",
     "Retrospective cohorts; different platforms, endpoints and sites; possible sample-composition and sex "
     "confounding; a two-factor clinical comparator; modest held-out sample sizes."),
]

RESULTS_A_HEAD = "Study A · Locked 30-gene model, time to treatment"
RESULTS_A = [
    "Applied once without refitting, the frozen model ranked external samples by treatment risk better than "
    "chance (C-index 0.720; 95% CI 0.620–0.814).",
    "Samples above the development-median score (n = 42) had a higher instantaneous treatment rate than those "
    "below it (n = 28): HR 3.95 (95% CI 1.63–9.57), log-rank P = 0.001.",
    "Repeating the full gene-discovery procedure inside nested cross-validation (2026) gave a more conservative "
    "internal estimate: 0.672 ± 0.058 across five folds.",
]
RESULTS_B_HEAD = "Study B · Clinical-genomic integration, failure-free survival"
RESULTS_B = [
    "All three models ranked held-out patients better than chance. Adding 29 genes to age and IGHV gave the "
    "highest C-index (0.733 vs 0.706).",
    "The paired gain, +0.027 (95% CI −0.028 to +0.087), includes zero: added value was _not_ demonstrated.",
    "The combined score still separated FFS: high vs low risk HR 5.00 (95% CI 2.39–10.47), "
    "P = 2.5 × 10^{−6}.",
]

GLOSSARY = [
    ("C-index", "probability that, of two comparable patients, the one with the earlier event had the higher "
     "predicted risk (0.5 = chance, 1 = perfect ranking)"),
    ("Hazard ratio", "ratio of instantaneous event rates between risk groups"),
    ("Calibration", "agreement between predicted and observed event probabilities"),
    ("Held-out / external", "data not used to build the model"),
]

CONCLUSIONS = [
    "*Answer to the question:* adding gene expression to age and IGHV produced a small, statistically "
    "inconclusive improvement in held-out discrimination.",
    "Gene expression nonetheless carried prognostic signal: a locked 30-gene model stratified treatment risk "
    "externally, and the combined RNA-seq score separated failure-free survival.",
    "Predicted 3-year risks exceeded observed risks, so the model cannot yet estimate an individual patient's "
    "risk.",
]
CALIB_NOTE = ("Why it matters: a patient told 43% when the observed risk is nearer 30% could face unnecessary "
              "worry or extra visits. Recalibration and validation in larger cohorts must come first.")

COMMUNITY_HEAD = "Community relevance"
COMMUNITY = ("Harris and Fort Bend counties average about 710 new leukemia diagnoses each year (all leukemia "
             "types, 2019–2023; not CLL-specific). Houston-area patients with CLL, many monitored for years "
             "before treatment, and their families live with this uncertainty. Better-calibrated estimates could "
             "eventually support counseling and follow-up planning. This study used public data, not local "
             "patient records.")

FUTURE_HEAD = "Beyond CLL"
FUTURE = ("The transferable element is the method, not the CLL genes. Follicular lymphoma or localized "
          "prostate cancer under active surveillance would each need new data, features, endpoints, validation "
          "and calibration. Next in CLL: comparison with full clinical scores (CLL-IPI, IPS-E) and "
          "recalibration.")

CAPTIONS = {
    "design": "Figure 1. Study design. Two separate investigations with different platforms, endpoints and "
              "cohorts; sample counts are not pooled.",
    "km_a": "Figure 2. External treatment-time evaluation. The locked model separated 70 external samples into "
            "groups with distinct time-to-treatment curves (HR 3.95, P = 0.001). Bands: 95% CI; ticks: censored.",
    "cindex": "Figure 3. Held-out clinical-genomic comparison (DFCI, n = 98). The combined model had the highest "
              "C-index, but the paired 95% CI for its gain includes no improvement.",
    "calib": "Figure 4. Clinical reliability. Mean predicted 3-year event risk was 43.0% vs 30.1% observed. "
             "Overestimated risk could lead to unnecessary worry or visits, so recalibration is needed before "
             "clinical use.",
    "framework": "Figure 5. Adapting the method, not the gene signature. Only CLL has been tested; each new disease "
                 "requires its own data and validation.",
    # composite-version extras
    "cindex_c": "Figure 3. Held-out clinical-genomic comparison (DFCI, n = 98). Left: C-index of each model. "
                "Right: paired gain of combined over clinical; its 95% CI includes zero.",
    "calib_c": "Figure 4. Clinical reliability. Left: mean predicted 3-year risk 43.0% vs 30.1% observed; "
               "overestimation could lead to unnecessary worry or visits. Right: 3-year censoring-adjusted AUC.",
    "km_b": "Figure 3 (right). Combined-model risk groups in held-out DFCI patients (high n = 52, 35 events; low "
            "n = 46, 9 events). Bands: 95% CI; ticks: censored.",
}

REFERENCES = [
    "Chuang, H.-Y., et al. (2012). Subnetwork-based analysis of chronic lymphocytic leukemia identifies pathways "
    "that associate with disease progression. _Blood, 120_(13), 2639–2649.",
    "Condoluci, A., et al. (2020). International prognostic score for asymptomatic early-stage chronic "
    "lymphocytic leukemia. _Blood, 135_(21), 1859–1869.",
    "Hallek, M., et al. (2018). iwCLL guidelines for diagnosis, indications for treatment, response assessment, "
    "and supportive management of CLL. _Blood, 131_(25), 2745–2760.",
    "Herold, T., et al. (2011). An eight-gene expression signature for the prediction of survival and time to "
    "treatment in chronic lymphocytic leukemia. _Leukemia, 25_(10), 1639–1645.",
    "Knisbacher, B. A., et al. (2022). Molecular map of chronic lymphocytic leukemia and its impact on outcome. "
    "_Nature Genetics, 54_(11), 1664–1674.",
    "National Cancer Institute & Centers for Disease Control and Prevention. (n.d.). _State Cancer Profiles: "
    "Incidence rates, leukemia, Texas counties, 2019–2023._ Retrieved November 2026.",
]

ACK = ("We thank the investigators who made the GEO (GSE39671, GSE22762) and CLL-map datasets publicly available, "
       "and [[HOSA advisor name]] for guidance. Analyses used open-source Python software. Study A's model "
       "was developed by A. Mehta before July 2026 and presented as a 2026 conference abstract. AI tools "
       "(Anthropic Claude; OpenAI ChatGPT) assisted with code review, figure preparation and editing; the "
       "authors reviewed and take responsibility for all content.")

# Membership-year labels used inside Figure 1
YEAR_NOTE_A = "Pre-existing model (before July 2026); nested re-test 2026"
YEAR_NOTE_B = "New 2026–27 analysis"
