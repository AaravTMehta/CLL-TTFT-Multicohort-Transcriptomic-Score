# Reproduce every result in results/ from the input files listed in config/data_manifest.tsv.
#   make install   create the environment (exact versions)
#   make all       run the full pipeline (~65 min on 2 CPUs)
#   make check     tests + confirm outputs match the committed versions (data byte-identical, figures pixel-identical)
#   make check-numeric  same, allowing last-digit round-off (use on any machine other than the original)
# Set CLL_DATA if the inputs are not in data/raw.

PY ?= python3
export CLL_DATA ?= $(CURDIR)/data/raw

.PHONY: install all verify core optimize figures test check check-numeric clean-cache

install:
	$(PY) -m pip install -r requirements.txt
	$(PY) -m pip install -e . --no-deps

verify:
	$(PY) pipeline/00_verify_inputs.py
	$(PY) pipeline/00b_rebuild_microarray_inputs.py

# Pre-registered analyses (OSF u5fsh, vepmd): locked Models 1-2
core: verify  # needs results/11_multicohort_loco_composition_free (run `make optimize` first on a clean checkout)
	$(PY) pipeline/01_reproduce_model1.py
	$(PY) pipeline/02_develop_model2.py
	$(PY) pipeline/03_random_signature_null.py
	$(PY) pipeline/04_calibration_tdauc.py
	$(PY) pipeline/05_cllmap_external_validation.py
	$(PY) pipeline/06_ighv_dependence.py
	$(PY) pipeline/07_nested_ranking.py
	$(PY) pipeline/08_u133ab_external_validation.py
	$(PY) pipeline/09_cohort_characteristics.py

# Post hoc multicohort optimisation (Dec 4, 2026): benchmark, Model 3
optimize: verify
	$(PY) pipeline/10_clinical_genomic_benchmark.py
	$(PY) pipeline/11_multicohort_loco.py
	$(PY) pipeline/11_multicohort_loco.py --microarray-only
	$(PY) pipeline/12_integrated_cllmap.py
	$(PY) pipeline/13_robustness.py
	$(PY) pipeline/14_lock_multicohort_model.py
	$(PY) pipeline/15_cell_composition.py
	$(PY) pipeline/16_bootstrap_added_value.py
	$(PY) pipeline/17_heldout_calibration_tdauc.py
	# main model (Model 4): same steps on the composition-filtered gene set defined in step 15 (identifier: composition_free)
	$(PY) pipeline/11_multicohort_loco.py --variant composition_free
	$(PY) pipeline/14_lock_multicohort_model.py --variant composition_free
	$(PY) pipeline/12_integrated_cllmap.py --variant composition_free
	$(PY) pipeline/13_robustness.py --variant composition_free
	$(PY) pipeline/16_bootstrap_added_value.py --variant composition_free
	$(PY) pipeline/17_heldout_calibration_tdauc.py --variant composition_free
	$(PY) pipeline/18_published_signatures.py
	$(PY) pipeline/19_model4_checks.py
	$(PY) pipeline/21_model4_sensitivity.py
	$(PY) pipeline/22_marker_adjustment.py
	$(PY) pipeline/23_technical_qc.py
	# fully nested added value, GSE22762 checks, attempted independent test (Dec 6, 2026)
	$(PY) pipeline/24_nested_added_value.py
	$(PY) pipeline/25_gse22762_time_origin.py
	$(PY) pipeline/26_gse123075_independent_test.py
	$(PY) pipeline/29_cllmap_subgroups.py

# needs a non-public file (GSE22762 treatment status from T. Herold, Dec 12, 2026); set CLL_PRIVATE to its folder
private:
	$(PY) pipeline/27_gse22762_treatment_status.py

# README animations and manuscript Figures 1-3, drawn from results/ only
figures:
	$(PY) pipeline/20_readme_figures.py
	$(PY) pipeline/28_figure2_km.py
	$(PY) pipeline/30_manuscript_figures_1_3.py

# optimize runs first: step 06 (WP3) also scores Model 4's held-out CLL-map risks written by step 11
all: optimize core figures

test:
	$(PY) -m pytest -q

check: test
	$(PY) tools/check_reproduction.py

# on a machine other than the original: every number must agree to 1e-8, figures pixel-identical
check-numeric: test
	$(PY) tools/check_numeric.py

clean-cache:
	rm -rf data/cache
