"""Every number quoted in README.md must match the committed results (no patient data needed).
Each entry: (README text that must appear, value computed from results/ formatted the same way)."""
import json
from pathlib import Path
import pytest
from cllttft.paths import RESULTS, REPO

README = (REPO / "README.md").read_text()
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
    b4 = J("16_bootstrap_added_value_composition_free/bootstrap_added_value.json")["cv_differences"]
    r4 = J("13_robustness_composition_free/robustness.json")
    c15 = J("15_cell_composition/cell_composition.json")
    s17 = J("17_heldout_calibration_tdauc_composition_free/heldout_calibration_tdauc.json")
    s18 = J("18_published_signatures/published_signatures.json")
    w1 = J("03_random_signature_null/random_signature_null.json")
    w4 = J("04_calibration_tdauc/calibration_tdauc.json")
    w2b = J("05_cllmap_external_validation/cllmap_external_validation.json")
    w2a = J("08_u133ab_external_validation/u133ab_external_validation.json")
    w3 = J("06_ighv_dependence/ighv_dependence.json")
    w5 = J("07_nested_ranking/nested_ranking.json")
    out = []
    # section 1 table: Model 4 and Model 3 nested held-out C with CI
    for k in ("GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI", "GSE39671"):
        out.append((f"{f3(m4[k]['C'])}** ({ci3(*m4[k]['ci'])})", "m4 " + k))
        out.append((f"{f3(m3[k]['C'])} ({ci3(*m3[k]['ci'])})", "m3 " + k))
    # Model 1 external C in CLL-map (WP2b)
    for k in ("ICGC", "DFCI"):
        out.append((f"{f3(w2b['model1']['by_cohort'][k]['C'])} ({ci3(*w2b['model1']['by_cohort'][k]['ci'])})", "m1 " + k))
    # added value (bootstrap)
    for key, txt in (("X-G", "expression score alone"), ("GX-G", "expression added to IGHV + genomics"), ("X-I", "gain over IGHV alone")):
        d = b4[key]
        out.append((f"{sgn3(d['diff'])} ({sgn3(d['ci'][0])} to {sgn3(d['ci'][1])})", key))
    d = b4["GX-X"]
    out.append((f"{sgn3(d['diff'])}, {sgn3(d['ci'][0])} to {sgn3(d['ci'][1])}", "GX-X"))
    # adjusted HR, td-AUC, within IGHV
    hr = r4["cox_multivariable"]["rows"]["score_z"]
    out.append((f"HR {hr['HR']:.2f} per SD ({hr['lo']:.2f}–{hr['hi']:.2f})", "HR adj"))
    out.append((f"{r4['td_auc']['2y']:.2f} at 2 years, {r4['td_auc']['5y']:.2f} at 5 years", "tdAUC"))
    out.append((f"C {f3(r4['C_within_mutated']['C'])}", "C M-CLL"))
    out.append((f"C {f3(r4['C_within_unmutated']['C'])}", "C U-CLL"))
    # composition (step 15)
    fr = c15["filtered_rerun"]["nested"]
    out.append((" / ".join(f3(fr[k]["C"]) for k in ("GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI")), "filtered rerun"))
    out.append((f"{c15['cllmap_adjusted']['filtered_score__genomics_plus_composition']['HR']:.2f}, p = 7", "HR filtered+comp"))
    for k, lab in (("GSE22762", "GSE22762 (HR "), ("CLLMAP_ICGC", "ICGC ("), ("CLLMAP_DFCI", "DFCI (")):
        out.append((f"{lab}{c15['per_cohort'][k]['HR_per_SD_adjusted'][0]:.2f}", "adj HR " + k))
    out.append((f"{c15['filtered_rerun']['n_genes_dropped']} composition-linked genes", "n dropped"))
    # calibration table (Model 4)
    for k, lab in (("GSE22762", "| GSE22762 |"), ("CLLMAP_ICGC", "| CLL-map ICGC |"), ("CLLMAP_DFCI", "| CLL-map DFCI |")):
        cs = s17[k]["calibration_slope"]
        out.append((f"{lab} {cs['estimate']:.2f} ({cs['bootstrap_ci'][0]:.2f}–{cs['bootstrap_ci'][1]:.2f})", "slope " + k))
    # published signatures table (step 18)
    pc, adj = s18["per_cohort"], s18["cllmap_adjusted"]
    for name in ("Herold_PS8", "CLL15_geneset", "Mosquera_290_geneset", "CD6", "BouSamra_20", "Model1_locked"):
        out.append((f"{f3(pc['CLLMAP_ICGC'][name]['C'])}", name + " ICGC"))
        out.append((f"{f3(pc['CLLMAP_DFCI'][name]['C'])}", name + " DFCI"))
        out.append((f"{adj[name]['HR_per_SD_adj_IGHV_genomics']:.2f} (p", name + " HR"))
        out.append((f"{f3(adj[name]['C_within_M_CLL'])}", name + " M-CLL"))
    # pre-registered
    out.append((f"p = {w1['nulls']['A_genome_wide']['empirical_p']:.3f}", "WP1 A"))
    out.append((f"p = {w1['nulls']['B_top100_variance']['empirical_p']:.2f}", "WP1 B"))
    out.append((f"calibration slope {w4['calibration_slope']['estimate']:.2f}", "WP4 slope"))
    out.append((f"Model 1 C {f3(w2a['models']['model1']['C'])} ({ci3(*w2a['models']['model1']['ci'])})", "WP2a m1"))
    out.append((f"Model 2 {f3(w2a['models']['model2']['C'])} ({ci3(*w2a['models']['model2']['ci'])})", "WP2a m2"))
    out.append((f"Model 4 C {f3(w2a['models']['model4_main']['C'])} ({ci3(*w2a['models']['model4_main']['ci'])})", "WP2a m4"))
    b = w3["WP3b"]["IGHV"]["model4_main_posthoc"]
    out.append((f"HR {b['HR_per_SD']:.2f} per SD, {sgn3(b['delta_C'])} C, 95% CI {sgn3(b['delta_C_ci'][0])} to {sgn3(b['delta_C_ci'][1])}", "WP3b m4"))
    out.append((f"C {w5['mean_C']:.3f} ± {w5['sd_C']:.3f}", "WP5"))
    # step 19
    s19 = J("19_model4_checks/model4_checks.json")
    for k, v in s19["A_cutoff_sensitivity"].items():
        out.append((f"| {k[2:]} | {v['n_genes_dropped']} | " + " | ".join(f3(v["nested"][h]["C"]) for h in ("GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI")) + f" | {f3(v['mean_C'])} |", "cut " + k))
    for h in ("GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI", "pooled_stratified"):
        d = s19["C_paired_model4_vs_model1"][h]
        out.append((f"{sgn3(d['diff'])} ({sgn3(d['ci'][0])} to {sgn3(d['ci'][1])})", "paired " + h))
    ph = s19["B_proportional_hazards"]
    out.append((f"p = {ph['cllmap_score_alone']['score_z']['p']:.2f} alone; p = {ph['cllmap_multivariable']['score_z']['p']:.2f} with", "PH"))
    E = s19["E_locked_specification"]
    for k, v in E["per_cohort"].items():
        out.append((f"| {f3(v['C'])} ({ci3(*v['ci'])}) |", "locked " + k))
        out.append((v["config_chosen_by_nested_procedure"], "chosen " + k))
    out.append((f"mean C {f3(E['mean_C'])} vs {f3(E['mean_C_nested_procedure'])}", "locked mean"))
    L = E["cllmap_locked_spec"]
    out.append((f"adjusted HR {L['HR_adj'][0]:.2f} per SD ({L['HR_adj'][1]:.2f}–{L['HR_adj'][2]:.2f})", "locked HR"))
    out.append((f"locked specification {f3(L['C_within_mutated_stratified'])}", "locked M-CLL"))
    out.append((f"pooled {sgn3(E['paired_vs_model1']['pooled_stratified']['diff'])} ({sgn3(E['paired_vs_model1']['pooled_stratified']['ci'][0])} to "
                f"{sgn3(E['paired_vs_model1']['pooled_stratified']['ci'][1])})", "locked vs M1"))
    for h, v in s19["F_random_gene_null"]["per_cohort"].items():
        out.append((f"| {f3(v['C_locked_spec'])} | {f3(v['null_mean'])} | {f3(v['null_p95'])} | {v['percentile']:.1f} |", "null " + h))
    g = s19["D_gene_biology"]["top50_ighv_associated"]
    out.append((f"{g['n_q_lt_0.05']} of the {g['n_tested']} highest-weight genes", "IGHV genes"))
    # step 21
    s21 = J("21_model4_sensitivity/model4_sensitivity.json")
    A = s21["A_training_only_composition_filter"]
    for h in ("GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI"):
        out.append((f"| {A[h]['n_genes_dropped']} | {f3(A[h]['procedure']['C'])} | {f3(A[h]['procedure']['C_global_filter_step11'])} | "
                    f"{f3(A[h]['locked_spec']['C'])} | {f3(A[h]['locked_spec']['C_global_filter_step19'])} |", "A21 " + h))
        b21 = s21["B_single_patient_fixed_reference"][h]
        out.append((f"| {f3(b21['C_within_batch'])} | {f3(b21['C_fixed_reference'])} | {f3(b21['spearman_scores'])} |", "B21 " + h))
    out.append((f"procedure {f3(A['mean_C_procedure'])} (all-cohort filter", "A21 mean"))
    c21 = s21["C_partial_CLL_IPI"]
    out.append((f"C {f3(c21['C_partial_IPI_stratified'])} for the partial CLL-IPI vs {f3(c21['C_score_stratified'])}", "C21 C"))
    out.append((f"HR {c21['HR_score_adj_partial_IPI'][0]:.2f} per SD ({c21['HR_score_adj_partial_IPI'][1]:.2f}–{c21['HR_score_adj_partial_IPI'][2]:.2f})", "C21 HR"))
    # step 22
    s22 = J("22_marker_adjustment/marker_adjustment.json")
    h = lambda v: f"{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f})"
    A22 = s22["A_expression_clusters"]
    for sc, k in (("score_z", "IGHV_plus_cluster"), ("lock_z", "IGHV_plus_cluster"), ("score_z", "IGHV_genomics_age_sex_plus_cluster"), ("lock_z", "IGHV_genomics_age_sex_plus_cluster")):
        out.append((h(A22[sc][k]["HR_per_SD"]), f"A22 {sc} {k}"))
    for sc in ("score_z", "lock_z"):
        for k, v in s22["B_epigenetics"][sc].items():
            out.append((h(v["HR_per_SD"]), f"B22 {sc} {k}"))
    cv = A22["cv_C"]; d = A22["cv_differences"]
    out.append((f"IGHV + cluster {f3(cv['I_EC'])} → + score {f3(cv['I_EC_X'])} (ΔC {sgn3(d['I_EC_X-I_EC']['dC'])}, {sgn3(d['I_EC_X-I_EC']['ci'][0])} to {sgn3(d['I_EC_X-I_EC']['ci'][1])})".replace("+−", "−"), "A22 dC I"))
    C22 = s22["C_competing_risk"]
    out.append((h(C22["fine_gray_treatment_adj_IGHV_genomics_age_sex"]["sHR"]), "C22 FG"))
    out.append((h(C22["composite_treatment_or_death_adj_score_z"]["HR"]), "C22 composite"))
    out.append((f"{C22['died_untreated']} of the {C22['died_untreated'] + C22['censored_alive']} censored", "C22 deaths"))
    D22 = s22["D_random_effects"]
    for k, lab in (("procedure", "procedure"), ("locked_specification", "locked specification")):
        v = D22[k]
        out.append((f"{lab} {f3(v['pooled_C'])} ({f3(v['ci'][0])}–{f3(v['ci'][1])}), I² {v['I2_percent']:.0f}%", "D22 " + k))
    # step 23
    s23 = J("23_technical_qc/technical_qc.json")
    pc = s23["A_single_genes"]["per_cohort"]
    out.append((" / ".join(f3(pc[h]["LPL"]) for h in ("GSE39671", "GSE22762", "CLLMAP_ICGC", "CLLMAP_DFCI")), "A23 LPL C"))
    d23 = s23["A_single_genes"]["model4_minus_best_single"]
    out.append((f"ΔC {sgn3(d23['pooled_stratified']['diff'])}, {f3(d23['pooled_stratified']['ci'][0])} to {f3(d23['pooled_stratified']['ci'][1])}", "A23 pooled"))
    out.append((f"{sgn3(d23['CLLMAP_ICGC']['diff'])}, {f3(d23['CLLMAP_ICGC']['ci'][0])} to {f3(d23['CLLMAP_ICGC']['ci'][1])}", "A23 ICGC"))
    b5 = s23["B_censoring_robust_C"]
    out.append((f"GSE39671 {f3(b5['GSE39671']['tau_5']['Model4_procedure']['uno'])}, GSE22762 {f3(b5['GSE22762']['tau_5']['Model4_procedure']['uno'])}, ICGC {f3(b5['CLLMAP_ICGC']['tau_5']['Model4_procedure']['uno'])}, DFCI {f3(b5['CLLMAP_DFCI']['tau_5']['Model4_procedure']['uno'])}", "B23 Uno"))
    c23 = s23["C_sex_qc"]
    out.append((f"{c23['n'] - c23['mismatches']} of {c23['n']} CLL-map patients", "C23 sex"))
    out.append((f"({c23['without_mismatches']['HR'][0]:.2f} vs {c23['all_patients']['HR'][0]:.2f} per SD)", "C23 HR"))
    f23 = s23["F_seed_stability"]["dC_IGHV_cluster"]
    out.append((f"{f3(f23['min'])} to {f3(f23['max'])}", "F23 seeds"))
    # step 24 (fully nested added value)
    s24 = J("24_nested_added_value/nested_added_value.json")
    C24, d24 = s24["C_mean_over_repeats"], s24["differences"]
    for k in ("I", "I_EC", "G", "G_EC"):
        d = d24[f"{k}_X-{k}"]
        out.append((f"| {f3(C24[k])} | {f3(C24[k + '_X'])} | {sgn3(d['dC'])} ({sgn3(d['ci'][0])} to {sgn3(d['ci'][1])}) |", "24 " + k))
    d = d24["X-I_EC"]
    out.append((f"| Expression score alone | {f3(C24['X'])} | — | vs IGHV + clusters {sgn3(d['dC'])} ({sgn3(d['ci'][0])} to {sgn3(d['ci'][1])}) |", "24 X"))
    out.append((f"C {f3(C24['XA'])} in CLL-map", "24 XA"))
    # step 25 (GSE22762 time origin)
    s25 = J("25_gse22762_time_origin/gse22762_time_origin.json")
    A25 = s25["A_internal_consistency"]
    out.append((f"U133A/B median {A25['GPL96']['alive_followup_median_years']:.2f} y, minimum {A25['GPL96']['alive_followup_min_years']:.2f} y", "25 A96"))
    out.append((f"U133 Plus 2.0 (median {A25['GPL570']['alive_followup_median_years']:.2f} y", "25 A570"))
    for k, lab in (("GSE39671", "GSE39671"), ("CLLMAP_ICGC", "CLL-map ICGC"), ("CLLMAP_DFCI", "CLL-map DFCI")):
        b, c_ = s25["B_nested_procedure_no_gse22762"][k], s25["C_locked_spec_no_gse22762"][k]
        out.append((f"| {lab} | {f3(b['C'])} ({ci3(*b['ci'])}) | {f3(b['C_with_GSE22762_in_training'])} | {f3(c_['C'])} | {f3(c_['C_with_GSE22762_in_training'])} |", "25 " + k))
    D25 = s25["D_pooled_three_cohorts"]
    out.append((f"{f3(D25['nested_no_gse22762']['pooled_C'])} ({ci3(*D25['nested_no_gse22762']['ci'])}) without GSE22762 vs {f3(D25['nested_with_gse22762_in_training']['pooled_C'])}", "25 D"))
    E25 = s25["E_cllmap_adjusted_no_gse22762"]
    e = E25["nested"]["IGHV_genomics_age_sex"]["HR_per_SD"]
    out.append((f"(HR {e[0]:.2f} per SD, {e[1]:.2f}–{e[2]:.2f}", "25 E"))
    F25 = s25["F_u133ab_no_gse22762_outcomes"]
    out.append((f"C {f3(F25['C_three_cohort_spec'])} ({ci3(*F25['ci'])}) on the 31 U133A/B patients vs {f3(F25['C_model4_locked'])}", "25 F"))
    # step 26
    s26 = J("26_gse123075_independent_test/feasibility.json")
    out.append((f"only {s26['annotation_rows']:,} differentially expressed non-coding probes ({100 * s26['fraction_of_probes_annotated']:.1f}% of probes", "26"))
    # Table 1 (step 09)
    for r in J("09_cohort_characteristics/cohort_characteristics.json")["ttft_cohorts"]:
        out.append((f"| {r['n']} | {r['events']} | {r['median_ttft_years']:.2f} | {r['median_followup_years']:.2f} |", "T1 " + r["cohort"]))
    return out


@pytest.mark.parametrize("text,label", claims())
def test_readme_number(text, label):
    assert text in README, f"README is out of date for {label}: expected to find '{text}'"
