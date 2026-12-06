"""Step 26 — Independent test of the locked Model 4 in GSE123075: feasibility gate of the pre-written plan
(prereg/ADDENDUM4_GSE123075_PLAN.md, committed f2a4b94 on Dec 6, 2026 before any outcome-linked analysis).

The plan fixes the probe-to-gene annotation as the gene-symbol column of the submitter's supplementary file
GSE123075_foldchange.txt.gz, used only if it annotates >= 90% of the series-matrix probes (otherwise it is an
outcome-filtered list and must not be used). GPL21827 (Arraystar Human LncRNA v4) carries no gene symbols on GEO.
This step reads ONLY the probe-ID, transcript-type and gene-symbol columns of that file (never its fold changes,
p-values or per-sample values) and the probe IDs of the series matrix, applies the gate and records the decision.
No expression value is linked to any outcome here. If the gate fails, the test is reported as not feasible with
public annotation, as the plan requires.
"""
import pandas as pd
from cllttft.paths import DATA, write_json
from cllttft.inputs import require

require("GSE123075_series_matrix.txt.gz", "GSE123075_foldchange.txt.gz")
ann = pd.read_csv(DATA / "GSE123075_foldchange.txt.gz", sep="\t", usecols=["ProbeName", "type", "GeneSymbol"])
probes = pd.read_csv(DATA / "GSE123075_series_matrix.txt.gz", sep="\t", comment="!", usecols=[0]).iloc[:, 0]
covered = probes.isin(ann.ProbeName).mean()
gate = bool(covered >= 0.90)
out = {"plan": "prereg/ADDENDUM4_GSE123075_PLAN.md (commit f2a4b94)",
       "series_matrix_probes": int(len(probes)), "annotation_rows": int(len(ann)),
       "annotation_transcript_types": {k: int(v) for k, v in ann.type.value_counts().items()},
       "fraction_of_probes_annotated": float(covered), "annotation_gate_90pct_passed": gate,
       "decision": ("proceed to scoring" if gate else
                    "NOT FEASIBLE with public annotation: the supplementary file is a filtered list of differentially "
                    "expressed non-coding probes (outcome-selected), and GPL21827 on GEO has no gene symbols. No score "
                    "was computed and no outcome was linked to expression. Next step: obtain the full GPL21827 "
                    "(Arraystar Human LncRNA v4) probe annotation from the manufacturer, amend the plan before use, "
                    "then score.")}
print(out)
write_json("26_gse123075_independent_test", "feasibility.json", out)
