# CLL-TTFT-Transcriptomic-Survival-Model

A machine-learning survival analysis pipeline for predicting time-to-first-treatment (TTFT) in chronic lymphocytic leukemia using transcriptomic data.

## Datasets

- GSE39671 (training)
- GSE22762 (external validation)

## Final Model

30-gene stability-selected Elastic Net Cox model

## Results

- Nested CV C-index: 0.6876 ± 0.0666
- External C-index: 0.7198
- HR: 3.95
- Log-rank p: 0.0010

## Pipeline

00 Setup
01 Download and Audit
02 Process Expression
03 Model Training and Evaluation
04 External Validation
05 Stability Selection
06 Compact Model Retraining
07 Compact External Validation
08 Benchmark Models
09 Time-Dependent AUC and Calibration
10 Biological Interpretation
11 Final Publication Figures and Tables
