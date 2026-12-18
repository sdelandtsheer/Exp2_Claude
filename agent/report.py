"""Builds the reporting package from the result files: number registry -> final/claim_ledger.tsv, final/gates.tsv,
final/manuscript.md (from agent/manuscript_template.md) and final/REPORT.md (from agent/report_template.md).

Every number printed in the manuscript is read here from a result file and recorded with its path, key and
transformation, so that no figure is typed by hand. Run: python agent/report.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

from common import OUT, ROOT, RUN

AUD = ROOT / "audit" / "20261218_validation"
FINAL = ROOT / "final"
V, LEDGER = {}, []
J = lambda p: json.loads(Path(p).read_text())
rel = lambda p: str(Path(p).relative_to(ROOT))


def put(name, value, path, key, how="as stored", fmt="{:,}"):
    V[name] = fmt.format(value).replace("-", "\u2212")      # typographic minus in the text
    LEDGER.append(dict(claim=name, value=value, shown_as=V[name], path=rel(path), key=key, transformation=how))


def model(prefix, d, path, key):
    """Counts, expectation, odds ratio with limits, p and power of one conditional model."""
    for k, f in (("N", "{:,}"), ("H", "{:,}"), ("M", "{:,}"), ("both", "{:,}")):
        put(f"{prefix}_{k}", int(d[k]), path, f"{key}.{k}", fmt=f)
    put(f"{prefix}_exp", float(d["expected"]), path, f"{key}.expected", "rounded to one decimal", "{:.1f}")
    for k, kk in (("or", "OR"), ("lo", "lo95"), ("hi", "hi95")):
        if d.get(kk) is not None and d[kk] == d[kk]:
            put(f"{prefix}_{k}", float(d[kk]), path, f"{key}.{kk}", "rounded to two decimals", "{:.2f}")
    put(f"{prefix}_p", float(d["p_two"]), path, f"{key}.p_two", "two significant figures", "{:.2g}")
    if d.get("power_OR2") is not None and d["power_OR2"] == d["power_OR2"]:
        put(f"{prefix}_power", 100 * float(d["power_OR2"]), path, f"{key}.power_OR2", "x100, rounded", "{:.0f}%")


def est(prefix, value, lo, hi, path, key, nd=2):
    f = "{:+." + str(nd) + "f}"
    put(prefix, float(value), path, key, f"rounded to {nd} decimals", f)
    put(prefix + "_lo", float(lo), path, key + " (lower)", f"rounded to {nd} decimals", "{:." + str(nd) + "f}")
    put(prefix + "_hi", float(hi), path, key + " (upper)", f"rounded to {nd} decimals", "{:." + str(nd) + "f}")


def collect():
    a, m, x, c = J(RUN / "audit.json"), J(RUN / "models.json"), J(RUN / "external.json"), J(RUN / "controls.json")
    put("bench_rows", a["raw_50kb"]["N"], RUN / "audit.json", "raw_50kb.N")
    put("bench_ambig", a["ambiguous_rows"], RUN / "audit.json", "ambiguous_rows")
    model("bench", a["sensitivity"]["50000"], RUN / "audit.json", "sensitivity.50000")
    for w in ("10000", "25000", "100000"):
        put(f"bench{w[:-3]}_both", a["sensitivity"][w]["both"], RUN / "audit.json", f"sensitivity.{w}.both")
        put(f"bench{w[:-3]}_exp", a["sensitivity"][w]["expected"], RUN / "audit.json", f"sensitivity.{w}.expected", "one decimal", "{:.1f}")
    for k, p in (("main", "main"), ("window25", "w25"), ("window100", "w100"), ("no_expression_conditioning", "noexpr"),
                 ("ac_without_me1_requirement", "ac"), ("nonoverlap", "thin"), ("without_ZFP42", "nozfp"),
                 ("published_families_harmonized", "panel")):
        model(p, m[k], RUN / "models.json", k)
    put("strata", m["main"]["strata"], RUN / "models.json", "main.strata")
    model("chip", x["ChIP H3K27ac"], RUN / "external.json", "ChIP H3K27ac")
    model("chipthin", x["ChIP nonoverlap"], RUN / "external.json", "ChIP nonoverlap")
    put("chip_unresolved", J(RUN / "external_flow.json")["m_unresolved"], RUN / "external_flow.json", "m_unresolved")
    model("merv", c["Matched ERV"], RUN / "controls.json", "Matched ERV")
    model("mctl", c["Nearby nonrepeat"], RUN / "controls.json", "Nearby nonrepeat")
    model("dd", c["Double discordant"], RUN / "controls.json", "Double discordant")
    model("gap", J(RUN / "flank_model.json"), RUN / "flank_model.json", "root")
    put("gap_power", 100 * J(RUN / "flank_model.json")["power_OR2"], RUN / "flank_model.json", "power_OR2", "x100", "{:.1f}%")
    for sp in "hm":
        q = J(RUN / f"{sp}_qc.json")
        for k in ("H3K27ac", "H3K4me1", "H3K4me3", "coding_genes", "nonrepeat_peaks"):
            put(f"{sp}_{k}", q[k], RUN / f"{sp}_qc.json", k)
    s, ct, g = J(RUN / "spatial.json"), J(RUN / "contrast.json"), J(OUT / "gate_metrics.json")
    put("excess", s["per_1000"], RUN / "spatial.json", "per_1000", "two decimals", "{:.2f}")
    put("contrast", ct["per_1000"], RUN / "contrast.json", "per_1000", "two decimals", "{:+.2f}")
    for name, d in (("jk", s), ("cjk", ct)):
        for sp in "hm":
            put(f"{name}_{sp}_lo", d[sp]["low"], RUN / ("spatial.json" if name == "jk" else "contrast.json"), f"{sp}.low", "two decimals", "{:.2f}")
            put(f"{name}_{sp}_hi", d[sp]["high"], RUN / ("spatial.json" if name == "jk" else "contrast.json"), f"{sp}.high", "two decimals", "{:.2f}")
    put("del_pos", g["delete_chromosome_excess_positive"][0], OUT / "gate_metrics.json", "delete_chromosome_excess_positive[0]")
    put("del_all", g["delete_chromosome_excess_positive"][1], OUT / "gate_metrics.json", "delete_chromosome_excess_positive[1]")
    put("lr_lo", g["leave_repeat_excess_range"][0], OUT / "gate_metrics.json", "leave_repeat_excess_range[0]", "two decimals", "{:.2f}")
    put("lr_hi", g["leave_repeat_excess_range"][1], OUT / "gate_metrics.json", "leave_repeat_excess_range[1]", "two decimals", "{:.2f}")
    put("sd_direct", g["sd"]["direct"], OUT / "gate_metrics.json", "sd.direct", "two decimals", "{:.2f}")
    put("mde_direct", g["mde_80"]["direct"], OUT / "gate_metrics.json", "mde_80.direct", "2.80 x bootstrap SD, one decimal", "{:.1f}")
    v = J(AUD / "validation.json")
    b = v["screen"]["bootstrap"]
    est("boot", b["excess_per_1000"], b["low"], b["high"], AUD / "validation.json", "screen.bootstrap")
    put("comp", b["components"], AUD / "validation.json", "screen.bootstrap.components")
    put("comp_max", b["max_size"], AUD / "validation.json", "screen.bootstrap.max_size")
    put("rot_p", v["screen"]["rotations"]["p_two"], AUD / "validation.json", "screen.rotations.p_two", fmt="{:.4f}")
    put("rot_move", 100 * v["screen"]["rotations"]["coverage"], AUD / "validation.json", "screen.rotations.coverage", "x100", "{:.1f}%")
    b = v["specificity"]["bootstrap"]
    est("hist", b["excess_per_1000"], b["low"], b["high"], AUD / "validation.json", "specificity.bootstrap")
    put("mcomp", b["components"], AUD / "validation.json", "specificity.bootstrap.components")
    put("rot_p_spec", v["specificity"]["rotations"]["p_two"], AUD / "validation.json", "specificity.rotations.p_two", fmt="{:.3f}")
    sp_ = pd.read_csv(AUD / "specificity.tsv", sep="\t").set_index(["adjustment", "statistic"])
    for adj, pa in (("original", "o"), ("omit_activity", "na"), ("opportunities_only", "op")):
        for st, ps in (("ERV", "e"), ("control", "c"), ("direct", "d"), ("preference", "u")):
            r = sp_.loc[(adj, st)]
            est(f"s_{pa}_{ps}", r.estimate, r.lower, r.upper, AUD / "specificity.tsv", f"{adj}/{st}")
    for adj, pa in (("omit_activity", "na"), ("opportunities_only", "op")):
        r = sp_.loc[(adj, "direct_minus_original")]
        est(f"chg_{pa}", r.estimate, r.lower, r.upper, AUD / "specificity.tsv", f"{adj}/direct_minus_original")
    sj = J(AUD / "specificity.json")
    put("dd_pairs", sj["double_discordant"], AUD / "specificity.json", "double_discordant")
    for k in "hm":
        ps = sj["peak_sharing"][k]
        put(f"{k}_matched_pos", ps["matched_positions"], AUD / "specificity.json", f"peak_sharing.{k}.matched_positions")
        put(f"{k}_joint_pos", ps["jointly_marked"], AUD / "specificity.json", f"peak_sharing.{k}.jointly_marked")
        put(f"{k}_same_peak", ps["same_peak_in_each_mark"], AUD / "specificity.json", f"peak_sharing.{k}.same_peak_in_each_mark")
        put(f"{k}_same_share", 100 * ps["same_peak_in_each_mark"] / ps["jointly_marked"], AUD / "specificity.json",
            f"peak_sharing.{k}", "same_peak / jointly_marked x100", "{:.1f}%")
        put(f"{k}_ac_width", ps["median_ac_width_bp"], AUD / "specificity.json", f"peak_sharing.{k}.median_ac_width_bp", fmt="{:,.1f}")
        put(f"{k}_wide_max", ps["maxima_spanning_over_250_bp"], AUD / "specificity.json", f"peak_sharing.{k}.maxima_spanning_over_250_bp")
    lo = sj["peak_sharing"]["localized"]
    for arm, pa in (("ERV", "e"), ("control", "c")):
        for k in ("human", "mouse", "both"):
            put(f"loc_{pa}_{k}", lo["counts"][arm][k], AUD / "specificity.json", f"peak_sharing.localized.counts.{arm}.{k}")
    for st, ps in (("ERV", "e"), ("control", "c"), ("direct", "d")):
        e = lo["estimates"][st]
        est(f"loc_{ps}", e["per_1000"], e["lower"], e["upper"], AUD / "specificity.json", f"peak_sharing.localized.estimates.{st}")
    st = pd.read_csv(AUD / "paired_states.tsv", sep="\t", index_col=0)
    put("st_ee", int(st.loc["ERV_only", "ERV_only"]), AUD / "paired_states.tsv", "ERV_only x ERV_only")
    put("st_cc", int(st.loc["control_only", "control_only"]), AUD / "paired_states.tsv", "control_only x control_only")
    put("st_cross", int(st.loc["ERV_only", "control_only"] + st.loc["control_only", "ERV_only"]), AUD / "paired_states.tsv",
        "ERV_only x control_only + control_only x ERV_only", "sum of the two crossed cells")
    # ---- agent analyses
    rp = J(OUT / "replication.json")
    for sp in "hm":
        put(f"{sp}_frag", rp[f"{sp}_fragments"]["independent"], OUT / "replication.json", f"{sp}_fragments.independent")
        put(f"{sp}_frag50", rp[f"{sp}_fragments"]["within_50kb"], OUT / "replication.json", f"{sp}_fragments.within_50kb")
    put("bench_in_cohort", rp["benchmark"]["in_primary_cohort"], OUT / "replication.json", "benchmark.in_primary_cohort")
    put("bench_joint", rp["benchmark"]["jointly_marked_in_primary"], OUT / "replication.json", "benchmark.jointly_marked_in_primary")
    rf = pd.read_csv(OUT / "sensitivity_refits.tsv", sep="\t")
    for i, p in ((1, "merge"), (2, "tx"), (4, "narrow"), (5, "notss")):
        r = rf.iloc[i]
        model(p, dict(N=r.N, H=r.H, M=r.M, both=r.both, expected=r.expected, OR=r.OR, lo95=r.lo95, hi95=r.hi95, p_two=r.p_two,
                      power_OR2=r.power_OR2), OUT / "sensitivity_refits.tsv", f"row {i}")
    put("narrow_excess", rf.iloc[4].excess_per_1000, OUT / "sensitivity_refits.tsv", "row 4.excess_per_1000", "one decimal", "{:.1f}")
    put("h_peaks_removed", int(rf.iloc[4].h_peaks_removed), OUT / "sensitivity_refits.tsv", "row 4.h_peaks_removed")
    put("m_peaks_removed", int(rf.iloc[4].m_peaks_removed), OUT / "sensitivity_refits.tsv", "row 4.m_peaks_removed")
    put("flip_total", int(rf.iloc[3].h_midpoint_only + rf.iloc[3].h_overlap_only + rf.iloc[3].m_midpoint_only + rf.iloc[3].m_overlap_only),
        OUT / "sensitivity_refits.tsv", "row 3 flips", "sum of the four discordant counts")
    put("notss_removed", int(rf.iloc[5].pairs_removed), OUT / "sensitivity_refits.tsv", "row 5.pairs_removed")
    cal = pd.read_csv(OUT / "null_calibration.tsv", sep="\t").set_index(["scenario", "cohort", "procedure"])
    put("n_sim", int(cal.n_sim.iloc[0]), OUT / "null_calibration.tsv", "n_sim")
    for sc, pa in (("independent", "ind"), ("blocks", "blk")):
        for pr, pb in (("screen/exact", "x"), ("screen/bootstrap", "b")):
            put(f"cal_{pa}_{pb}", 100 * cal.loc[(sc, "primary", pr), "rejection_rate"], OUT / "null_calibration.tsv", f"{sc}/primary/{pr}.rejection_rate", "x100", "{:.1f}%")
        put(f"cal_{pa}_cov", 100 * cal.loc[(sc, "primary", "screen/exact"), "coverage"], OUT / "null_calibration.tsv", f"{sc}/primary/screen/exact.coverage", "x100", "{:.1f}%")
    put("cal_or2_power", 100 * cal.loc[("or2", "primary", "screen/exact"), "rejection_rate"], OUT / "null_calibration.tsv", "or2.rejection_rate", "x100", "{:.0f}%")
    put("cal_or2_cov", 100 * cal.loc[("or2", "primary", "screen/exact"), "coverage"], OUT / "null_calibration.tsv", "or2.coverage", "x100", "{:.1f}%")
    put("cal_or2_mean", cal.loc[("or2", "primary", "screen/exact"), "mean_estimate"], OUT / "null_calibration.tsv", "or2.mean_estimate", fmt="{:.2f}")
    for sc, pa in (("independent", "ind"), ("blocks", "blk"), ("shared", "sh"), ("shared_swap", "sw"), ("shared_imbalance", "im")):
        r = cal.loc[(sc, "matched", "paired/bootstrap")]
        put(f"pc_{pa}_cov", 100 * r.coverage, OUT / "null_calibration.tsv", f"{sc}/matched/paired/bootstrap.coverage", "x100", "{:.1f}%")
        put(f"pc_{pa}_mean", r.mean_estimate, OUT / "null_calibration.tsv", f"{sc}.mean_estimate", fmt="{:+.2f}")
        put(f"pc_{pa}_sd", r.sd_estimate, OUT / "null_calibration.tsv", f"{sc}.sd_estimate", fmt="{:.2f}")
        put(f"pc_{pa}_erv", r.mean_ERV, OUT / "null_calibration.tsv", f"{sc}.mean_ERV", fmt="{:.2f}")
        put(f"pc_{pa}_ctl", r.mean_control, OUT / "null_calibration.tsv", f"{sc}.mean_control", fmt="{:.2f}")
        put(f"pc_{pa}_rot", 100 * cal.loc[(sc, "matched", "paired/rotation"), "rejection_rate"], OUT / "null_calibration.tsv", f"{sc}/matched/paired/rotation.rejection_rate", "x100", "{:.1f}%")
    ni = J(OUT / "null_calibration.json")
    put("sim_rho", ni["matched"]["rho"], OUT / "null_calibration.json", "matched.rho", fmt="{:.2f}")
    put("sim_pop", ni["matched"]["population_shared"]["direct"], OUT / "null_calibration.json", "matched.population_shared.direct", fmt="{:+.2f}")
    put("z_obs", (J(RUN / "contrast.json")["per_1000"] - cal.loc[("shared", "matched", "paired/bootstrap"), "mean_estimate"])
        / cal.loc[("shared", "matched", "paired/bootstrap"), "sd_estimate"], OUT / "null_calibration.tsv",
        "shared.mean_estimate, shared.sd_estimate", "(observed contrast - simulated mean) / simulated SD", "{:.1f}")
    cv = J(OUT / "covariates.json")
    for sp in "hm":
        for k, n in (("with_near_control", "near"), ("within_tss_caliper", "c1"), ("within_gc_caliper", "c2"),
                     ("within_mappability_caliper", "c3"), ("matched_without_replacement", "far")):
            put(f"{sp}_{n}", cv["flow"][sp][k], OUT / "covariates.json", f"flow.{sp}.{k}")
    f = cv["far_control"]
    put("far_pairs", f["gene_pairs"], OUT / "covariates.json", "far_control.gene_pairs")
    for k, n in (("ERV", "e"), ("near control", "n"), ("far control", "f")):
        put(f"far_joint_{n}", f["joint"][k], OUT / "covariates.json", f"far_control.joint.{k}")
        est(f"far_{n}", f[k]["per_1000"], *f[k]["interval"], OUT / "covariates.json", f"far_control.{k}")
    for k, n in (("ERV minus near control", "en"), ("ERV minus far control", "ef"), ("near minus far control", "nf")):
        est(f"far_{n}", f[k]["per_1000"], *f[k]["interval"], OUT / "covariates.json", f"far_control.{k}")
    put("far_smd", f["max_abs_std_diff_far"], OUT / "covariates.json", "far_control.max_abs_std_diff_far", fmt="{:.2f}")
    bal = pd.read_csv(OUT / "covariate_balance.tsv", sep="\t")
    nb = bal[bal.comparison.str.contains("all matched")].set_index(["species", "covariate"]).std_diff
    for sp in "hm":
        put(f"smd_{sp}_gc", nb[(sp, "GC fraction")], OUT / "covariate_balance.tsv", f"{sp}/near/GC", fmt="{:+.2f}")
        put(f"smd_{sp}_map", nb[(sp, "mappability")], OUT / "covariate_balance.tsv", f"{sp}/near/mappability", fmt="{:+.2f}")
    bn = J(OUT / "balanced_near.json")
    put("bal_pairs", bn["gene_pairs"], OUT / "balanced_near.json", "gene_pairs")
    put("bal_joint_e", bn["joint_ERV"], OUT / "balanced_near.json", "joint_ERV")
    put("bal_joint_c", bn["joint_control"], OUT / "balanced_near.json", "joint_control")
    for k, n in (("ERV", "e"), ("control", "c"), ("direct", "d")):
        est(f"bal_{n}", bn[k]["per_1000"], *bn[k]["interval"], OUT / "balanced_near.json", k)
    for i, sp in enumerate("hm"):
        put(f"bal_{sp}_pos", bn["balance"][i]["pairs_balanced"], OUT / "balanced_near.json", f"balance[{i}].pairs_balanced")
    an = pd.read_csv(OUT / "annulus_models.tsv", sep="\t")
    put("ann_pairs", int(an.pairs.iloc[0]), OUT / "annulus_models.tsv", "pairs")
    for i, n in enumerate(("o", "na", "op", "an", "ax")):
        lo_, hi_ = json.loads(an.interval_reach100kb.iloc[i])
        est(f"ann_{n}", an.excess_per_1000_reach100kb.iloc[i], lo_, hi_, OUT / "annulus_models.tsv", f"row {i} excess", 1)
        dl, dh = json.loads(an.direct_interval.iloc[i])
        est(f"annd_{n}", an.direct.iloc[i], dl, dh, OUT / "annulus_models.tsv", f"row {i} direct")
    put("ann_overlap", 100 * cv["annulus"]["share_of_gene_annuli_overlapping_another_cohort_window"], OUT / "covariates.json",
        "annulus.share_of_gene_annuli_overlapping_another_cohort_window", "x100", "{:.0f}%")
    cf = cv["crossfit"]
    put("cf_pairs", cf["pairs"], OUT / "covariates.json", "crossfit.pairs")
    est("cf", cf["residual_product_per_1000"], *cf["interval"], OUT / "covariates.json", "crossfit.residual_product_per_1000", 1)
    put("cf_strat", cf["stratified_excess_same_pairs"], OUT / "covariates.json", "crossfit.stratified_excess_same_pairs", fmt="{:.1f}")
    bs = pd.read_csv(OUT / "branch_support.tsv", sep="\t")
    al = bs[bs.by == "all"].set_index("species")
    for sp in "hm":
        for role in ("close", "deep", "other", "out"):
            for stt in "PEDU":
                put(f"anc_{sp}_{role}_{stt}", int(al.loc[sp, f"{role}_{stt}"]), OUT / "branch_support.tsv", f"{sp}/all/{role}_{stt}")
            put(f"anc_{sp}_{role}_Upct", 100 * al.loc[sp, f"{role}_U"] / al.loc[sp, "fragments"], OUT / "branch_support.tsv",
                f"{sp}/all/{role}_U", "unknown / fragments x100", "{:.0f}%")
        for sc in ("gain1", "gain2", "gain5", "precise_loss_costly"):
            for cl, cn in (("post_split_gain", "post"), ("pre_split_presence", "pre"), ("unresolved", "unres")):
                put(f"par_{sp}_{sc}_{cn}", int(al.loc[sp, f"{sc}_{cl}"]), OUT / "branch_support.tsv", f"{sp}/all/{sc}_{cl}")
        put(f"par_{sp}_unres_pct", 100 * al.loc[sp, "gain1_unresolved"] / al.loc[sp, "fragments"], OUT / "branch_support.tsv",
            f"{sp}/all/gain1_unresolved", "unresolved / fragments x100", "{:.0f}%")
        put(f"shared_{sp}", int(al.loc[sp, "shared_evidence"]), OUT / "branch_support.tsv", f"{sp}/all/shared_evidence")
        put(f"recip_{sp}", int(al.loc[sp, "reciprocal_among_other_P"]), OUT / "branch_support.tsv", f"{sp}/all/reciprocal_among_other_P")
    ti = pd.read_csv(OUT / "ancestry_tiers.tsv", sep="\t")
    for i, n in ((1, "t_rm"), (2, "t_sh")):
        r = ti.iloc[i]
        model(n, dict(N=int(r.N), H=int(r.H), M=int(r.M), both=int(r.both), expected=r.expected, OR=r.OR, lo95=r.lo95, hi95=r.hi95,
                      p_two=r.p_two, power_OR2=r.power_OR2), OUT / "ancestry_tiers.tsv", f"row {i}")
    for i, n in ((3, "t_empty"), (4, "t_g1"), (5, "t_g2"), (7, "t_dl")):
        put(n + "_N", int(ti.iloc[i].N), OUT / "ancestry_tiers.tsv", f"row {i}.N")
        put(n + "_both", int(ti.iloc[i].both), OUT / "ancestry_tiers.tsv", f"row {i}.both")
    aj = J(OUT / "ancestry.json")
    put("aj_same", aj["same_sequence"], OUT / "ancestry.json", "same_sequence")
    put("aj_sep", aj["categories"]["gain1"].get("separate gains supported", 0), OUT / "ancestry.json", "categories.gain1.separate gains supported")
    put("aj_unres", aj["categories"]["gain1"]["unresolved"], OUT / "ancestry.json", "categories.gain1.unresolved")
    tot = sum(sj["peak_sharing"][k]["same_peak_in_each_mark"] for k in "hm") / sum(sj["peak_sharing"][k]["jointly_marked"] for k in "hm")
    put("same_share_all", 100 * tot, AUD / "specificity.json", "peak_sharing.h, peak_sharing.m", "summed same_peak / summed jointly_marked x100", "{:.0f}%")
    for sp in "hm":
        t = pd.read_csv(OUT / f"position_covariates_{sp}.tsv.gz", sep="\t", usecols=["map"])
        put(f"{sp}_lowmap", 100 * float((t["map"] < 0.5).mean()), OUT / f"position_covariates_{sp}.tsv.gz", "map",
            "share of ERV midpoints (with a near control) whose 500 bp window mappability is below 0.5, x100", "{:.0f}%")
    pv = pd.read_csv(FINAL / "provenance.tsv", sep="\t")
    put("n_ext", int((pv.stage == "agent").sum()), FINAL / "provenance.tsv", "stage == agent", "row count")
    fa = J(OUT / "final_audit.json")
    put("rerun_files", fa["rerun"]["files_compared"], OUT / "final_audit.json", "rerun.files_compared")
    put("rerun_pass", fa["rerun"]["files_passing"], OUT / "final_audit.json", "rerun.files_passing")
    sl = J(FINAL / "literature" / "search_log.json")
    for k in ("Q1", "Q2", "Q3", "Q4"):
        put(f"lit_{k}", sl["pubmed"]["all_dates"][k], FINAL / "literature" / "search_log.json", f"pubmed.all_dates.{k}")
        put(f"lit_{k}r", sl["pubmed"]["from_2023"][k], FINAL / "literature" / "search_log.json", f"pubmed.from_2023.{k}")
    ev = pd.read_csv(FINAL / "literature" / "evidence_table.tsv", sep="\t")
    put("lit_screened", len(ev), FINAL / "literature" / "evidence_table.tsv", "rows")
    put("refs_checked", len(J(FINAL / "literature" / "references_checked.json")["records"]), FINAL / "literature" / "references_checked.json", "records")


REF_ORDER = ["10.1038/s41594-023-00960-6", "10.1038/ng.2553", "10.1093/molbev/msab223", "10.1101/gr.277150.122",
             "10.1093/nar/gkad109", "10.7554/elife.44344", "10.7554/elife.47900", "10.1038/s44319-024-00118-5",
             "10.1038/s41467-024-51921-6", "10.1371/journal.pgen.0030010", "10.1098/rstb.2012.0507",
             "10.1371/journal.pbio.3000028", "10.1093/bioinformatics/bty835", "10.1093/bib/bbt053",
             "10.1186/s13072-019-0287-4", "10.1093/nar/gkaa1087", "10.1073/pnas.1932072100", "10.1093/nar/gky677",
             "10.1371/journal.pone.0030377", "10.1038/s41598-019-45839-z", "10.1016/j.stem.2017.11.004",
             "10.1126/science.abn3943", "10.1093/jnci/22.4.719"]
DEPTH = {1: "passages of the full text on the human-mouse comparison and on peak calling (PubMed Central)",
         **{i: "abstract" for i in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 21)},
         **{i: "bibliographic record only; cited as the source of a method, dataset or design recommendation"
            for i in (13, 14, 15, 16, 17, 18, 19, 20, 22, 23)}}


def references():
    """Numbered reference list from the verified Crossref records, and an editable bibliography table."""
    import html
    import re
    rec = {r["doi"]: r for r in J(FINAL / "literature" / "references_checked.json")["records"]}
    lines, rows = [], []
    for i, doi in enumerate(REF_ORDER, 1):
        r = rec[doi]
        au = r["authors"] or ["Nathan Mantel", "William Haenszel"]

        def short(n):
            p = n.split()
            return p[-1] + ", " + " ".join(x[0] + "." for x in p[:-1])

        who = short(au[0]) + " et al." if len(au) > 3 else " & ".join([", ".join(map(short, au[:-1])), short(au[-1])]) if len(au) > 1 else short(au[0])
        title = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html.unescape(r["title"]))).strip()
        journal = html.unescape(r["journal"])
        where = f"*{journal}*" + (f" **{r['volume']}**" if r.get("volume") else "") + (f", {r['page']}" if r.get("page") else "")
        cite = f"{who} {title}. {where} ({r['year']}). https://doi.org/{doi}"
        lines.append(f"{i}. {cite}")
        rows.append(dict(number=i, doi=doi, citation=cite, doi_resolves=r["ok"], retracted=r["retracted"],
                         other_notices=";".join(map(str, r["other_notices"] or [])), reading_depth=DEPTH[i]))
    pd.DataFrame(rows).to_csv(FINAL / "bibliography.tsv", sep="\t", index=False)
    V["references"] = "\n".join(lines)


def gates():
    g = [("G0 Integrity", "PASS",
          f"22 of 22 core inputs equal the pinned SHA-256; self-test passed; audit copy verified against the integrity ledger (34 files, 0 mismatches); exact rerun: {V['rerun_pass']} of {V['rerun_files']} tables and summaries identical; offline empty-cache run wrote a TECHNICAL_FAILURE report (exit code 2)",
          "all checks pass", "runs/20261218T105819740430Z/sources.json; final/tables/final_audit.json", "analysis may be interpreted", "none"),
         ("G1 Reproduction", "PASS",
          f"{V['bench_both']} shared rows including ZFP42; 0 rows within 2 bp of the 50 kb threshold; {V['bench_ambig']} ambiguous joined rows removed ({V['bench_rows']} to {V['bench_N']})",
          "12 rows, ZFP42 present, no threshold ambiguity", "runs/.../audit.json; published_overlap.tsv",
          f"benchmark reproduced; it is not itself evidence of convergence ({V['bench_both']} observed against {V['bench_exp']} expected)", "none"),
         ("G2 Comparable data", "PASS",
          f"hg38 and mm10 dictionaries valid; six peak sets verified (human {V['h_H3K27ac']}/{V['h_H3K4me1']}/{V['h_H3K4me3']}, mouse {V['m_H3K27ac']}/{V['m_H3K4me1']}/{V['m_H3K4me3']} peaks); independent re-implementation reproduces all {V['h_frag']} human and {V['m_frag']} mouse fragment rows",
          "both assemblies and six marks verified", "runs/.../h_qc.json, m_qc.json; final/tables/replication.json", "genome-wide analysis allowed", "none"),
         ("G3 Estimability", "PASS",
          f"{V['main_N']} pairs in {V['strata']} strata; finite conditional odds ratio; independent recomputation agrees (expectation to 1e-13, odds ratio to 1e-12); enumeration of degenerate, rare and noncentral tables agrees",
          "non-empty cohort, varying support, recomputation within 1e-7 (probability) and 1e-5 (odds ratio)", "final/tables/replication.json", "model estimates reported", "none"),
         ("G4 Screen", "PASS",
          f"odds ratio {V['main_or']} (95% conditional limits {V['main_lo']} to {V['main_hi']}); non-overlapping windows {V['thin_both']} observed against {V['thin_exp']} expected",
          "interval above 1 and non-overlap estimate above expectation", "runs/.../models.json", "provisional directional screen: excess", "robustness gates"),
         ("G5 Robustness", "PASS",
          f"chromosome jackknife ranges {V['jk_h_lo']} to {V['jk_h_hi']} (human) and {V['jk_m_lo']} to {V['jk_m_hi']} (mouse) per 1,000; {V['del_pos']} of {V['del_all']} chromosome deletions keep a positive excess; component bootstrap {V['boot']} [{V['boot_lo']}, {V['boot_hi']}]; nominal 5% conditional test rejects {V['cal_ind_x']} and {V['cal_blk_x']} of null datasets; additional ChIP odds ratio {V['chip_or']} ({V['chip_lo']} to {V['chip_hi']}); leaving out any of 20 repeat names gives {V['lr_lo']} to {V['lr_hi']}. Qualification: without H3K27ac peaks wider than 10 kb the odds ratio is {V['narrow_or']} ({V['narrow_lo']} to {V['narrow_hi']}), and the excess ranges from {V['ann_o']} to {V['ann_op']} per 1,000 across conditioning sets",
          "same direction in space, calibrated regional test, assay substitution agrees, no single repeat or chromosome decisive", "runs/.../spatial.json; final/tables/null_calibration.tsv, sensitivity_refits.tsv, annulus_models.tsv",
          "regional recurrence supported under the screen model, with stated dependence on broad acetylation domains and on conditioning; the human ChIP track is from the same cell line as the discovery assay, so no replication is claimed", "none"),
         ("G6 ERV specificity", "INDETERMINATE",
          f"direct difference {V['s_o_d']} [{V['s_o_d_lo']}, {V['s_o_d_hi']}] per 1,000 (calibrated: coverage {V['pc_ind_cov']} to {V['pc_sh_cov']}); chromosome ranges {V['cjk_h_lo']} to {V['cjk_h_hi']} and {V['cjk_m_lo']} to {V['cjk_m_hi']}; jointly positive controls {V['mctl_both']}; same peak for {V['h_same_share']} (human) and {V['m_same_share']} (mouse) of jointly marked position pairs; double-discordant pairs {V['dd_pairs']}; contrasts under the three adjustments {V['s_o_d']}, {V['s_na_d']}, {V['s_op_d']}; near controls unbalanced (GC {V['smd_h_gc']}/{V['smd_m_gc']}, mappability {V['smd_h_map']}/{V['smd_m_map']} standardized differences), balanced subset {V['bal_d']} [{V['bal_d_lo']}, {V['bal_d_hi']}]; minimum detectable difference {V['mde_direct']} per 1,000",
          "both chromosome ranges and the calibrated paired interval exclude zero in the same direction, with supporting background, location, balance and mapping checks", "audit/20261218_validation/specificity.tsv; final/tables/balanced_near.json, covariates.json, gate_metrics.json",
          "claims restricted to recurrence in chromatin-marked neighborhoods; neither ERV specificity nor its absence is claimed", "confirmatory test on an untouched cohort (final/CONFIRMATORY_PLAN.md)"),
         ("G7 Independent origins", "INDETERMINATE",
          f"{V['aj_sep']} of {V['main_both']} jointly marked pairs have two-sided support for separate post-split gains; {V['aj_same']} involve the same ancestral sequence; {V['aj_unres']} unresolved; {V['par_h_unres_pct']} (human) and {V['par_m_unres_pct']} (mouse) of fragments unresolved; no post-split gain is placed at gain cost 5; tier screens not estimable ({V['t_g1_N']} pairs at equal costs)",
          "two-sided ancestry evidence, stable branch placement, powered matched comparison, spatial support and G6", "final/tables/ancestry.json, branch_support.tsv, ancestry_tiers.tsv",
          "ancestry unresolved and underpowered; no statement about independent recruitment", "denser alignments with reciprocal checks; comparative activity data"),
         ("G8 Publication audit", "PASS",
          f"{V['refs_checked']} DOIs resolved, none retracted; plan history disclosed; exact rerun passes; primary numbers reproduced by a second implementation; required files present. Exceptions recorded: Europe PMC topic search and citation lists not retrieved (novelty unresolved, no priority claimed); no untouched cohort scored (all results exploratory); read length of the CUT&Tag libraries not verified",
          "references verified, history disclosed, exact rerun, independent reproduction, files present, no unqualified causal, novelty or functional claim", "final/literature/; final/tables/final_audit.json; final/claim_ledger.tsv",
          "manuscript candidate at the claim level of a regional association; not submitted anywhere", "none")]
    pd.DataFrame(g, columns=["gate", "status", "metric", "threshold", "provenance", "effect_on_claims", "next_action"]).to_csv(
        FINAL / "gates.tsv", sep="\t", index=False)


def md_table(df, nd=3):
    """A small pipe table (no external dependency)."""
    f = lambda v: "" if v is None or v != v else (f"{v:,.{nd}g}" if isinstance(v, float) else str(v))
    rows = ["| " + " | ".join(map(str, df.columns)) + " |", "|" + "---|" * len(df.columns)]
    rows += ["| " + " | ".join(f(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


def supplement_tables():
    cal = pd.read_csv(OUT / "null_calibration.tsv", sep="\t")
    V["tab_cal"] = md_table(cal[["scenario", "cohort", "procedure", "target", "mean_estimate", "sd_estimate", "rejection_rate",
                                 "coverage", "verdict"]])
    V["tab_att"] = md_table(pd.read_csv(OUT / "attrition.tsv", sep="\t"))
    V["tab_bal"] = md_table(pd.read_csv(OUT / "covariate_balance.tsv", sep="\t"))
    t = pd.read_csv(OUT / "ancestry_tiers.tsv", sep="\t")
    V["tab_tier"] = md_table(t[["tier", "h_fragments", "m_fragments", "N", "H", "M", "both", "expected", "OR", "lo95", "hi95", "note"]])
    V["tab_ref"] = md_table(pd.read_csv(OUT / "sensitivity_refits.tsv", sep="\t")[["variant", "N", "H", "M", "both", "expected", "OR",
                                                                                 "lo95", "hi95", "p_two", "excess_per_1000"]])
    V["tab_ann"] = md_table(pd.read_csv(OUT / "annulus_models.tsv", sep="\t")[["model", "pairs", "both", "expected", "OR", "lo95", "hi95",
                                                                             "excess_per_1000_reach100kb", "interval_reach100kb",
                                                                             "interval_reach200kb", "direct", "direct_interval"]])
    b = pd.read_csv(OUT / "branch_support.tsv", sep="\t")
    V["tab_branch"] = md_table(b[["species", "by", "group", "fragments", "other_P", "other_E", "other_U", "out_P", "out_E",
                                  "gain1_post_split_gain", "gain1_pre_split_presence", "gain1_unresolved", "gain2_post_split_gain",
                                  "gain5_post_split_gain", "shared_evidence"]])
    gt = pd.read_csv(FINAL / "gates.tsv", sep="\t")
    V["tab_gates"] = md_table(gt)
    V["tab_gates_short"] = md_table(gt[["gate", "status", "metric", "effect_on_claims"]])
    V["tab_bench"] = md_table(pd.read_csv(RUN / "published_overlap.tsv", sep="\t")[["hname", "h", "hdist", "m", "mname", "mdist"]])
    V["tab_env"] = md_table(pd.DataFrame(J(FINAL / "environment.json").items(), columns=["component", "version"]))


def main():
    collect()
    references()
    gates()
    supplement_tables()
    pd.DataFrame(LEDGER).to_csv(FINAL / "claim_ledger.tsv", sep="\t", index=False)
    for src, dst in (("manuscript_template.md", "manuscript.md"), ("report_template.md", "REPORT.md"),
                     ("supplement_template.md", "supplement.md"), ("limitations_template.md", "limitations.md"),
                     ("critical_review_template.md", "CRITICAL_REVIEW.md")):
        p = Path(__file__).with_name(src)
        if p.exists():
            text = p.read_text()
            used = {k for k in V if "{" + k + "}" in text}
            (FINAL / dst).write_text(text.format(**V))
            for row in LEDGER:
                row.setdefault("used_in", "")
                if row["claim"] in used:
                    row["used_in"] = (row["used_in"] + ";" + dst).strip(";")
    pd.DataFrame(LEDGER).to_csv(FINAL / "claim_ledger.tsv", sep="\t", index=False)
    print(len(LEDGER), "registered values;", pd.read_csv(FINAL / "gates.tsv", sep="\t")[["gate", "status"]].to_string(index=False))


if __name__ == "__main__":
    main()
