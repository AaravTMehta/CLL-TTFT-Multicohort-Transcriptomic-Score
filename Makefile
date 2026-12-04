# Reproduce every result in results/ from the input files listed in config/data_manifest.tsv.
#   make install   create the environment (exact versions)
#   make all       run the full pipeline (~15 min on 2 CPUs)
#   make check     tests + confirm the rerun changed nothing tracked by git
# Set CLL_DATA if the inputs are not in data/raw.

PY ?= python3
export CLL_DATA ?= $(CURDIR)/data/raw

.PHONY: install all verify core optimize figures test check clean-cache

install:
	$(PY) -m pip install -r requirements.txt
	$(PY) -m pip install -e . --no-deps

verify:
	$(PY) pipeline/00_verify_inputs.py

# Pre-registered analyses (OSF u5fsh, vepmd): locked Models 1-2
core: verify
	$(PY) pipeline/01_reproduce_model1.py
	$(PY) pipeline/02_develop_model2.py
	$(PY) pipeline/03_random_signature_null.py
	$(PY) pipeline/04_calibration_tdauc.py
	$(PY) pipeline/05_cllmap_external_validation.py

# Post hoc multicohort optimisation (Dec 4, 2026): benchmark, Model 3
optimize: verify
	$(PY) pipeline/10_clinical_genomic_benchmark.py
	$(PY) pipeline/11_multicohort_loco.py
	$(PY) pipeline/11_multicohort_loco.py --microarray-only
	$(PY) pipeline/12_integrated_cllmap.py
	$(PY) pipeline/13_robustness.py
	$(PY) pipeline/14_lock_model3.py

# README / docs figures, drawn from results/ only
figures:
	$(PY) pipeline/20_readme_figures.py

all: core optimize figures

test:
	$(PY) -m pytest -q

check: test
	@git diff --quiet -- results models docs/figures && echo "Reproduced: results/ and models/ unchanged by the rerun." \
	  || (git diff --stat -- results models docs/figures; echo "Differences found (see above)."; exit 1)

clean-cache:
	rm -rf data/cache
