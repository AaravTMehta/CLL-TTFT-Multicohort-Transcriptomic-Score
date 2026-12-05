"""cllttft — a multicohort transcriptomic score for time to first treatment (TTFT) in chronic lymphocytic leukemia.

Modules
-------
paths       repository / data / results locations
inputs      input-file manifest and SHA-256 verification
microarray  GSE39671 and GSE22762 (GPL570) loaders
cllmap      CLL-map (ICGC + DFCI) TTFT cohort, genomics and RNA-seq expression
harmonize   cross-platform expression harmonisation for multicohort models
cox         stratified ridge Cox and univariate score statistics
metrics     concordance, bootstrap intervals
validation  repeated cross-validation helpers
loco        multicohort model family and (nested) leave-one-cohort-out validation
geo         GEO series-matrix reader and probe -> gene collapse
models      locked Model 1 / 2 / 3 / 4 loaders and scoring
cli         --variant option shared by the multicohort steps
plotting    deterministic figure style
"""
__version__ = "1.0.0"
