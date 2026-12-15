"""Every number quoted in docs/RESULTS.md must match the committed results (no patient data needed).
Each entry: (README text that must appear, value computed from results/ formatted the same way)."""
import json
from pathlib import Path
import pytest
from cllttft.paths import RESULTS, REPO

README = (REPO / "docs/RESULTS.md").read_text()
J = lambda p: json.loads((RESULTS / p).read_text())
f3 = lambda x: f"{x:.3f}"
f2 = lambda x: f"{x:.2f}"


def ci3(lo, hi):
    return f"{lo:.3f}–{hi:.3f}"


def sgn3(x):
    return ("+" if x >= 0 else "−") + f"{abs(x):.3f}"


def claims():
    m4 = J("11_multicohort_loco_composition_free/multicohort_loco.json")["nested_loco"]
    m3 = J("11_multicohort_loco/multicohort_loco.json")["nested_loco"]
    w2b = J("05_cllmap_external_validation/cllmap_external_validation.json")
    w2a = J("08_u133ab_external_validation/u133ab_external_validation.json")["models"]
    w3 = J("06_ighv_dependence/ighv_dependence.json")
    r4 = J("13_robustness_composition_free/robustness.json")
    s19 = J("19_model4_checks/model4_checks.json")
    s22 = J("22_marker_adjustment/marker_adjustment.json")
    s23 = J("23_technical_qc/technical_qc.json")
    s24 = J("24_nested_added_value/nested_added_value.json")
    s25 = J("25_gse22762_time_origin/gse22762_time_origin.json")
    s27 = J("27_gse22762_treatment_status/gse22762_treatment_status.json")
    s29 = J("29_cllmap_subgroups/cllmap_subgroups.json")
    out = []
    H = ("GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI")
    # model table: Model 4 and Model 3 procedures with CI, locked specification, Model 1 in CLL-map
    for k in H:
        out.append((f"**{f3(m4[k]['C'])}** ({ci3(*m4[k]['ci'])})", "m4 " + k))
        out.append((f"{f3(m3[k]['C'])} ({ci3(*m3[k]['ci'])})", "m3 " + k))
        out.append((f"| {f3(s19['E_locked_specification']['per_cohort'][k]['C'])} |", "locked " + k))
    for k in ("ICGC", "DFCI"):
        v = w2b["model1"]["by_cohort"][k]
        out.append((f"{f3(v['C'])} ({ci3(*v['ci'])})", "m1 " + k))
    out.append((f"C {f3(m4['GSE39671']['C'])} (GSE39671), {f3(m4['GSE22762']['C'])} (GSE22762), {f3(m4['CLLMAP_ICGC']['C'])} (CLL-map ICGC), "
                f"{f3(m4['CLLMAP_DFCI']['C'])} (CLL-map DFCI)", "headline"))
    D = s22["D_random_effects"]["procedure"]
    out.append((f"pooled {f3(D['pooled_C'])} ({ci3(*D['ci'])}), I² {D['I2_percent']:.0f}%, 95% prediction interval "
                f"{D['prediction_interval_95'][0]:.2f}–{D['prediction_interval_95'][1]:.2f}", "pooled"))
    # U133A/B test set
    out.append((f"Model 4 C {f3(w2a['model4_main']['C'])} ({ci3(*w2a['model4_main']['ci'])}); Models 1 and 2: "
                f"{f3(w2a['model1']['C'])} and {f3(w2a['model2']['C'])}", "U133AB"))
    out.append((f"training: {f3(s25['F_u133ab_no_gse22762_outcomes']['C_three_cohort_spec'])}", "U133AB no GSE22762"))
    # untreated at sampling (step 27)
    P = s27["pooled_both_platforms"]
    out.append((f"C {f3(P['naive']['model4_clean']['C'])} (n {P['naive']['n']}); strict definition {f3(P['naive_strict']['model4_clean']['C'])}; "
                f"all {P['all']['n']} patients {f3(P['all']['model4_clean']['C'])}", "step 27"))
    # adjusted HRs
    hr = r4["cox_multivariable"]["rows"]["score_z"]
    out.append((f"HR {hr['HR']:.2f} per SD ({hr['lo']:.2f}–{hr['hi']:.2f})", "HR adj"))
    A22 = s22["A_expression_clusters"]["score_z"]["IGHV_plus_cluster"]["HR_per_SD"]
    out.append((f"{A22[0]:.2f} after IGHV + expression clusters", "HR clusters"))
    B22 = s22["B_epigenetics"]["score_z"]["everything_public"]["HR_per_SD"]
    out.append((f"{B22[0]:.2f} ({B22[1]:.2f}–{B22[2]:.2f}) after all public markers", "HR all markers"))
    # transported added value (step 24)
    d = s24["differences"]
    for k, lab in (("I_EC_XA-I_EC", "over IGHV + clusters"), ("G_EC_XA-G_EC", "over IGHV + genomics + age + sex + clusters")):
        v = d[k]
        out.append((f"{sgn3(v['dC'])} ({sgn3(v['ci'][0])} to {sgn3(v['ci'][1])}) {lab}", "24 " + k))
    out.append((f"C {f3(s24['C_mean_over_repeats']['XA'])} in CLL-map", "24 XA"))
    # IGHV
    aucs = [w3["WP3a"][c]["model4_main_posthoc"]["auc"] for c in ("GSE28654", "GSE51529", "GSE9992")]
    out.append((f"AUC {min(aucs):.2f}–{max(aucs):.2f}", "IGHV AUC"))
    C29 = s29["C_ighv_subgroups"]
    out.append((f"within IGHV-mutated CLL C {f3(C29['mutated']['C'])}, within unmutated {f3(C29['unmutated']['C'])} "
                f"(interaction P {C29['interaction_p']:.3f}", "IGHV subgroups"))
    # specificity
    pct = [v["percentile"] for v in s19["F_random_gene_null"]["per_cohort"].values()]
    out.append((f"{min(pct):.0f}th–{max(pct):.0f}th percentile", "random null"))
    d23 = s23["A_single_genes"]["model4_minus_best_single"]["pooled_stratified"]
    out.append((f"ΔC {sgn3(d23['diff'])}, {f3(d23['ci'][0])} to {f3(d23['ci'][1])}", "LPL"))
    # without GSE22762 (step 25)
    B25 = s25["B_nested_procedure_no_gse22762"]
    out.append((" / ".join(f3(B25[k]["C"]) for k in ("GSE39671", "CLLMAP_ICGC", "CLLMAP_DFCI")), "25 B"))
    D25 = s25["D_pooled_three_cohorts"]
    out.append((f"pooled {f3(D25['nested_no_gse22762']['pooled_C'])} vs {f3(D25['nested_with_gse22762_in_training']['pooled_C'])}", "25 D"))
    e = s25["E_cllmap_adjusted_no_gse22762"]["nested"]["IGHV_genomics_age_sex"]["HR_per_SD"]
    out.append((f"CLL-map HR {e[0]:.2f} per SD", "25 E"))
    # cohort table (step 09)
    for r in J("09_cohort_characteristics/cohort_characteristics.json")["ttft_cohorts"]:
        out.append((f"| {r['n']} | {r['events']} | {r['median_ttft_years']:.2f} | {r['median_followup_years']:.2f} |", "T1 " + r["cohort"]))
    return out


@pytest.mark.parametrize("text,label", claims())
def test_readme_number(text, label):
    assert text in README, f"README is out of date for {label}: expected to find '{text}'"
