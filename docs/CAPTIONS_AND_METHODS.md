# Figure captions and zero-follow-up Methods sentence (Dec 9, 2026)

Numbers from the committed result files (see docs/MANUSCRIPT_MAP.md).

## Methods sentence (zero recorded follow-up)

Three CLL-map patients (two in ICGC, one in DFCI) had no recorded follow-up time; they contributed no events and no risk time and were kept in the models. Excluding them did not change the held-out C-index in either cohort (ICGC 0.713 with and without them; DFCI 0.792 with and without them; tools/check_zero_followup.py).

## Figure 1. Held-out discrimination of the Model 4 procedure in four cohorts

Held-out C-index for each cohort, with the cohort estimate shown first and the pooled estimate second. Three evaluations are shown and labelled separately. (1) Nested procedure, where the score is chosen and fitted without the held-out cohort: GSE39671 0.642, GSE22762 0.768, CLL-map ICGC 0.713, CLL-map DFCI 0.792. (2) Locked specification refit, in which the configuration was chosen using all four cohorts and is therefore optimistic. (3) Final locked weights applied to the 31 patients in the U133A/B test set (C 0.645; 95% CI 0.488 to 0.802). Model 4 was developed post hoc after all training outcomes were known; the OSF registrations cover Models 1 and 2 only. Pooled nested C = 0.73 (random-effects, 95% CI 0.67 to 0.79; I² = 76%, tau² = 0.003, Q p = 0.006; 95% prediction interval 0.46 to 0.99; reviewer_checks_2.json, D_random_effects).

## Figure 2. CLL-map benchmark

Expression score compared with IGHV status, genomic lesions, and their combinations in CLL-map (10 repetitions of 5-fold cross-validation). Post hoc analysis. The nested score is trained partly on CLL-map patients, so gains over IGHV plus expression clusters are reported in Table 2 and should be read as inflated.

## Figure 3. Kaplan-Meier curves by held-out score tertile, per cohort

Time to first treatment in each held-out cohort, split into tertiles of the held-out score (cut points from the score alone). Numbers at risk are shown below each plot. Log-rank p: GSE39671 p = 0.004 (n = 130); GSE22762 p = 4 x 10^-10 (n = 70); CLL-map ICGC p = 5 x 10^-20 (n = 240); CLL-map DFCI p = 2 x 10^-11 (n = 95). Post hoc.

## Figure 4. Within-IGHV-mutated CLL (M-CLL)

Time to first treatment in IGHV-mutated CLL (n = 217, 79 events; C = 0.674 within mutated patients), split into held-out score tertiles, with numbers at risk. Log-rank p = 2 x 10^-8. The within-unmutated result (C = 0.551; log-rank p = 0.01) is reported in the text and not plotted, because the low tertile has only 3 patients. Report the mutated and unmutated results together. Post hoc.
