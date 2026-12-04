"""Checks that need the patient-level inputs; skipped automatically when data/raw is absent."""
import json
import pytest
from cllttft.paths import DATA, RESULTS

needs_data = pytest.mark.skipif(not (DATA / "gse22762_X_gene_aligned.tsv.gz").exists(), reason="patient data not available")


@needs_data
def test_inputs_verified():
    from cllttft.inputs import verify
    v = verify(required_only=True)
    assert (v.status == "OK").all(), v[v.status != "OK"]


@needs_data
def test_model1_sanity_gate():
    from cllttft.microarray import load_cohort
    from cllttft.models import model1, score
    from cllttft.metrics import cindex_lifelines
    X, y = load_cohort("gse22762")
    assert abs(cindex_lifelines(y.time_years, y.event, score(X, model1(), mode="dev")[0]) - 0.7197909862834748) < 1e-12


@needs_data
def test_cllmap_cohort_definition():
    from cllttft.cllmap import cohort
    c = cohort()
    assert len(c) == 335 and c.event.sum() == 178
    assert c.groupby("cohort").event.agg(["size", "sum"]).to_dict() == {"size": {"DFCI": 95, "ICGC": 240}, "sum": {"DFCI": 47, "ICGC": 131}}


def test_headline_numbers_recorded():
    """The committed results must contain the numbers quoted in README.md."""
    r4 = json.loads((RESULTS / "11_multicohort_loco_composition_free" / "multicohort_loco.json").read_text())["nested_loco"]
    assert [round(r4[k]["C"], 3) for k in ("GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI", "GSE39671")] == [0.768, 0.713, 0.792, 0.642]
    r = json.loads((RESULTS / "11_multicohort_loco" / "multicohort_loco.json").read_text())["nested_loco"]
    assert round(r["GSE22762"]["C"], 3) == 0.805 and round(r["CLLMAP_DFCI"]["C"], 3) == 0.781
    assert round(r["CLLMAP_ICGC"]["C"], 3) == 0.699 and round(r["GSE39671"]["C"], 3) == 0.652
