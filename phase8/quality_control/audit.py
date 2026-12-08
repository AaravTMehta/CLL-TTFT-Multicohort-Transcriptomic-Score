"""Phase 8 scientific + compliance audit.

1. Every numeric claim on the poster is matched to a value recomputed/verified by the Phase 7 data
   layer (which asserts against the Phase 4 freeze). Unmatched numbers are listed for manual review.
2. Forbidden-claim scan (causal / superiority / clinical-readiness / cross-disease wording).
3. Figure text sizes measured at print size; image count per variant; placeholders listed.
Writes audit_report.json and prints a summary. Exit code 1 on any failed check."""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PH8 = HERE.parent
REPO = PH8.parent
sys.path.insert(0, str(REPO / "phase7/scripts")); sys.path.insert(0, str(PH8 / "content"))
sys.path.insert(0, str(PH8 / "source"))
import data  # noqa: E402
import content as T  # noqa: E402

A_df, A = data.study_a_external(); B = data.study_b_results(); N = data.study_b_cohorts(); E4 = data.study_a_nested()
pred = data.dfci_predictions()
hiB = pred.combined.values >= B["km_stats"]["threshold"]
core = json.loads((REPO / "FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json").read_text())["datasets"]
f3 = lambda v: f"{v:.3f}"
sg = lambda v: (f"{v:+.3f}").replace("-", "−")
E6 = B["e06"]["combined"]["3"]

CHECKS = [  # (text that must appear on poster, verified value it represents, description)
    (f"n = {core['development']['n']}", "130", "Study A development n"),
    (f"{core['development']['events']}", "67", "Study A development events"),
    (f"n = {core['external_validation']['n']}", "70", "Study A external n"),
    (f"{core['external_validation']['events']} events", "35", "Study A external events"),
    (f"C-index {f3(A['cindex'])}", "0.720", "Study A external C-index"),
    (f"{f3(A['cindex_ci'][0])}–{f3(A['cindex_ci'][1])}", "0.620–0.814", "Study A C-index CI"),
    (f"HR {A['hr']:.2f}", "3.95", "Study A HR"),
    (f"{A['hr_ci'][0]:.2f}–{A['hr_ci'][1]:.2f}", "1.63–9.57", "Study A HR CI"),
    (f"P = {A['logrank_p']:.3f}", "0.001", "Study A log-rank P (0.00104, 3 dp)"),
    (f"(n = {A['high']})", "42", "Study A high-risk n"), (f"(n = {A['low']})", "28", "Study A low-risk n"),
    (f"{E4['mean']:.3f} ± {E4['sd']:.3f}", "0.672 ± 0.058", "nested CV mean ± SD"),
    ("five folds", "5", "outer folds"),
    (f"n = {N['ICGC']['n']}", "253", "ICGC n"), (f"n = {N['DFCI']['n']}", "98", "DFCI n"),
    (f"n = {N['NHLBI']['n']}", "10", "NHLBI n"),
    (f"C-index {f3(B['c']['combined'])} vs {f3(B['c']['clinical'])}", "0.733 vs 0.706", "Study B C-indices"),
    (f"({f3(B['c']['combined'])} vs {f3(B['c']['clinical'])})", "0.733 vs 0.706", "Study B C-indices (results)"),
    (sg(B["diff"]["combined-clinical"][0]), "+0.027", "paired ΔC"),
    (f"95% CI {sg(B['diff']['combined-clinical'][1][0])} to {sg(B['diff']['combined-clinical'][1][1])}",
     "95% CI −0.028 to +0.087", "paired ΔC CI"),
    (f"HR {B['km_stats']['hr']:.2f}", "5.00", "Study B HR"),
    (f"{B['km_stats']['hr_ci'][0]:.2f}–{B['km_stats']['hr_ci'][1]:.2f}", "2.39–10.47", "Study B HR CI"),
    ("P = 2.5 × 10^{−6}", f"{B['km_stats']['logrank_p']:.1e}", "Study B log-rank P"),
    (f"{E6['predicted']*100:.1f}%", "43.0%", "3-y mean predicted risk"),
    (f"{E6['observed']*100:.1f}%", "30.1%", "3-y observed risk"),
    (f"{B['n_boot']:,}", "5,000", "bootstrap resamples"),
    ("710", "605 + 105 (State Cancer Profiles 2019–2023, all leukemia)", "local burden"),
]
POSTER_TEXT = " ".join([T.TITLE, T.SUBTITLE, T.HOOK, T.QUESTION, T.LOCAL]
                       + [h + " " + b for h, b in T.ABSTRACT] + [h + " " + b for h, b in T.METHODS]
                       + T.RESULTS_A + T.RESULTS_B + [T.RESULTS_A_HEAD, T.RESULTS_B_HEAD]
                       + [k + " " + v for k, v in T.GLOSSARY] + T.CONCLUSIONS
                       + [T.CALIB_NOTE, T.COMMUNITY, T.FUTURE] + list(T.CAPTIONS.values()) + [T.ACK])
report = {"numeric_checks": [], "fail": []}
for needle, verified, desc in CHECKS:
    ok = needle in POSTER_TEXT
    report["numeric_checks"].append({"claim": desc, "poster_text": needle, "verified_value": verified, "present": ok})
    if not ok:
        report["fail"].append(f"missing/mismatched: {desc} ({needle})")
# internal consistency of derived values
assert int(hiB.sum()) == 52 and int(pred.event[hiB].sum()) == 35 and int((~hiB).sum()) == 46 and int(pred.event[~hiB].sum()) == 9
assert abs(B["auc3"][2] - 0.812073) < 1e-6 and abs(B["brier3"][2] - 0.174291) < 1e-6

# unmatched numbers for manual review
nums = sorted(set(re.findall(r"(?<![\w])[−+]?\d[\d,]*(?:\.\d+)?%?", POSTER_TEXT)))
known = set(re.findall(r"(?<![\w])[−+]?\d[\d,]*(?:\.\d+)?%?", " ".join(c[0] for c in CHECKS)))
report["numbers_not_in_checklist"] = [n for n in nums if n not in known]

# forbidden / risky wording
BAD = [r"\bsuperior", r"\boutperform", r"\bproves?\b", r"\bcauses?\b", r"\bprotective genes?\b", r"\brisk genes?\b",
       r"\bfirst[- ]ever\b", r"\bnovel\b", r"\brevolution", r"\btransform", r"\bgroundbreaking\b", r"\bsave lives\b",
       r"\bready for clinical\b", r"\bvalidated in Houston\b", r"time to first treatment from diagnosis",
       r"\bMD Anderson\b", r"\bpartnership\b", r"\bunique patients\b"]
report["risky_wording_hits"] = [(b, m.group(0)) for b in BAD for m in re.finditer(b, POSTER_TEXT, re.I)]
if report["risky_wording_hits"]:
    report["fail"].append("risky wording present")
# required qualifiers present
REQ = {"inconclusive gain stated": "inconclusive", "zero-crossing stated": "includes zero",
       "overestimation stated": "overestimat", "all-leukemia qualifier": "all leukemia types",
       "not CLL-specific": "not CLL-specific", "public data only": "public data, not local patient records",
       "method not genes": "method, not the CLL genes", "clinical comparator named": "age and IGHV",
       "FFS defined": "failure-free survival (FFS)", "Study A endpoint": "time to treatment",
       "AI disclosure": "AI tools", "prior-work disclosure": "before July 2026"}
report["required_qualifiers"] = {k: (v in POSTER_TEXT) for k, v in REQ.items()}
report["fail"] += [f"missing qualifier: {k}" for k, ok in report["required_qualifiers"].items() if not ok]

# placeholders (submission blockers)
src = (PH8 / "content/content.py").read_text()
report["placeholders"] = re.findall(r"\[\[(.+?)\]\]", src)

# figure text sizes (print size) and image counts
import runpy  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.text import Text  # noqa: E402
_close = plt.close; plt.close = lambda *a, **k: None
ns = runpy.run_path(str(PH8 / "source/poster_figs.py"), run_name="audit")
sizes = {}
for fn in ["fig_design", "fig_km_a", "fig_cindex_single", "fig_cindex_composite", "fig_km_b", "fig_calib",
           "fig_calib_composite", "fig_framework"]:
    plt.close = _close; plt.close("all"); plt.close = lambda *a, **k: None
    ns[fn]()
    fz = [t.get_fontsize() for f in map(plt.figure, plt.get_fignums()) for t in f.findobj(Text)
          if t.get_visible() and t.get_text().strip()]
    sizes[fn] = {"min_pt": min(fz), "max_pt": max(fz)}
plt.close = _close
report["figure_min_font_pt"] = sizes
report["fail"] += [f"figure text < 24 pt: {k}" for k, v in sizes.items() if v["min_pt"] < 24 - 1e-6]
layout = {v: json.loads((PH8 / f"final/poster_{v}_layout.json").read_text()) for v in ("strict", "composite")}
report["image_count"] = {v: sum(1 for f in L["flows"] for it in f["items"] if it["kind"] == "fig")
                         for v, L in layout.items()}
report["fail"] += [f"image count out of range: {v}" for v, n in report["image_count"].items() if not 2 <= n <= 5]
(HERE / "audit_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False))
print(json.dumps({k: report[k] for k in ("fail", "numbers_not_in_checklist", "placeholders", "image_count",
                                          "figure_min_font_pt")}, indent=1, ensure_ascii=False))
sys.exit(1 if report["fail"] else 0)
