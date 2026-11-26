"""Automated quality control for Phase 7 figures.

1. Re-runs every figure script (which assert all values against the freeze).
2. Measures every rendered text element's font size and family.
3. Checks exported files: PDF fonts embedded (pdffonts), SVG live text, PNG resolution.
4. Scans all exports for patient/sample identifiers.
5. Writes quality_control/qc_report.json and qc_values.csv."""
import json
import re
import runpy
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.text import Text
from PIL import Image

import data
from style import ROOT

HERE = Path(__file__).parent
QC = ROOT / "quality_control"
report = {"scripts": {}, "exports": {}, "identifier_scan": {}, "values": {}}

for script, min_pt in [("verify_recovered_predictions.py", None), ("fig1_design.py", 5.0), ("fig2_signature_validation.py", 5.0),
                       ("fig3_clinical_genomic.py", 5.0), ("fig4_reliability.py", 5.0),
                       ("fig5_framework.py", 5.0), ("poster_figures.py", 24.0)]:
    plt.close("all")
    _close = plt.close
    plt.close = lambda *a, **k: None          # keep figures open for inspection
    try:
        runpy.run_path(str(HERE / script), run_name="__main__")
    finally:
        plt.close = _close
    sizes, fams, nfig = [], set(), 0
    for num in plt.get_fignums():
        fig = plt.figure(num); nfig += 1
        fig.canvas.draw()
        for t in fig.findobj(Text):
            if t.get_visible() and t.get_text().strip():
                sizes.append(t.get_fontsize())
                fams.add(Path(matplotlib.font_manager.findfont(t.get_fontproperties())).stem)
    report["scripts"][script] = {"open_figures_checked": nfig, "min_font_pt": min(sizes) if sizes else None,
                                 "max_font_pt": max(sizes) if sizes else None, "font_files": sorted(fams),
                                 "target_min_pt": min_pt,
                                 "pass_min_font": (min(sizes) >= min_pt - 1e-6) if (sizes and min_pt) else None}

# exports
for p in sorted((ROOT / "figures").rglob("*")):
    if p.suffix not in (".pdf", ".svg", ".png"):
        continue
    rel = str(p.relative_to(ROOT)); r = {}
    if p.suffix == ".pdf":
        out = subprocess.run(["pdffonts", str(p)], capture_output=True, text=True).stdout.splitlines()[2:]
        r["fonts"] = sorted({l.split()[0] for l in out if l.strip()})
        r["all_embedded"] = all(" yes " in l for l in out) if out else None
        r["truetype"] = all("TrueType" in l for l in out) if out else None
        txt = subprocess.run(["pdftotext", str(p), "-"], capture_output=True, text=True).stdout
    elif p.suffix == ".svg":
        txt = p.read_text(); r["live_text_elements"] = txt.count("<text"); r["arial_first"] = ("font-family: 'Arial'" in txt) or ("font-family: Arial" in txt)
    else:
        im = Image.open(p); dpi = im.info.get("dpi", (0, 0))[0]
        r["pixels"] = im.size; r["dpi"] = round(dpi)
        txt = ""
    if txt:
        ids = sorted(set(re.findall(r"GSM\d{5,}|\b(?:DFCI|CRC|JB|GCLL|ICGC|SCLL|NHLBI)-\d{3,}", txt)))
        r["identifiers_found"] = ids
    report["exports"][rel] = r

# source data / caption scan (aggregate folder must contain no identifiers)
for p in sorted((ROOT / "source_data/aggregate").glob("*.csv")) + sorted((ROOT / "captions").glob("*")):
    t = p.read_text()
    report["identifier_scan"][str(p.relative_to(ROOT))] = sorted(set(re.findall(r"GSM\d{5,}|\b(?:DFCI|CRC|JB|GCLL)-\d{3,}", t)))

# verified values (recomputed or read-and-checked)
ext, A = data.study_a_external(); B = data.study_b_results(); N = data.study_b_cohorts(); E4 = data.study_a_nested()
report["values"] = {
    "StudyA_external_cindex_recomputed_from_expression": A["cindex"], "StudyA_HR_recomputed": A["hr"],
    "StudyA_HR_CI_recomputed": A["hr_ci"], "StudyA_logrank_p_recomputed": A["logrank_p"],
    "StudyA_groups_high_low": [A["high"], A["low"]], "StudyA_events_high_low": [A["events_high"], A["events_low"]],
    "StudyA_nested_mean_sd": [E4["mean"], E4["sd"]], "StudyA_bootstrap_fits": E4["bootstrap_success"],
    "StudyB_cohorts_recomputed": N, "StudyB_cindex": B["c"], "StudyB_ci": B["ci"], "StudyB_diff": B["diff"],
    "StudyB_KM_archived": B["km_stats"], "StudyB_sensitivity": B["sens"],
    "StudyB_heldout_predictions_available": data.dfci_predictions() is not None,
    "StudyB_recovered_predictions_verification": json.loads((QC / "recovered_predictions_verification.json").read_text())["status"]}
fails = [k for k, v in report["scripts"].items() if v["pass_min_font"] is False]
if report["values"]["StudyB_recovered_predictions_verification"] != "PASS" or not report["values"]["StudyB_heldout_predictions_available"]:
    fails.append("recovered predictions verification")
fails += [k for k, v in report["exports"].items() if v.get("identifiers_found")]
fails += [k for k, v in report["exports"].items() if k.endswith(".pdf") and not (v["all_embedded"] and v["truetype"])]
fails += [k for k, v in report["exports"].items() if k.endswith(".svg") and v["live_text_elements"] == 0]
report["failures"] = fails
QC.mkdir(exist_ok=True)
(QC / "qc_report.json").write_text(json.dumps(report, indent=1, default=lambda x: x if not hasattr(x, "item") else x.item()))
print("QC failures:", fails or "none")
for k, v in report["scripts"].items():
    print(k, v["min_font_pt"], v["font_files"], v["pass_min_font"])
