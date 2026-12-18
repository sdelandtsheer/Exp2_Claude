"""Figures 1-4 of the manuscript, each with its machine-readable source table (final/figures/source).

Run inside a kernel in which the figure-style helpers are loaded (apply_figure_style, panel_letter, render_check),
or stand-alone, where plain matplotlib defaults of the same sizes are used. Vector output: SVG (for the Markdown
manuscript) and PDF (for the typeset manuscript) written from the same figure object; a PNG copy for checking.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path("/home/claude/exp2_claude")
RUN = ROOT / "runs" / "20261218T105819740430Z"
AUD = ROOT / "audit" / "20261218_validation"
TAB = ROOT / "final" / "tables"
FIG = ROOT / "final" / "figures"
(FIG / "source").mkdir(parents=True, exist_ok=True)
if "apply_figure_style" in globals():
    apply_figure_style(sizes=(9, 8, 7))
else:
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 8, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight", "pdf.fonttype": 42, "axes.titlelocation": "left"})
    panel_letter = lambda ax, s, **k: ax.text(-0.18, 1.04, s, transform=ax.transAxes, fontweight="bold", fontsize=10)
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["savefig.bbox"] = "standard"           # files are exactly the declared width; margins are set by hand
HUM, MOU, ERV, CTL, FAR, INK = "#2F5D9B", "#C2571A", "#12766F", "#6B6B6B", "#A9A9A9", "#111111"
J = lambda p: json.loads(Path(p).read_text())


def save(fig, name, src):
    src.to_csv(FIG / "source" / f"{name}.tsv", sep="\t", index=False)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(FIG / f"{name}.{ext}")
    return fig


def forest(ax, d, color=INK, x="est", lo="lo", hi="hi", marker="o"):
    """Horizontal intervals, first row on top; d needs label and the three numeric columns."""
    y = np.arange(len(d))[::-1]
    for yi, (_, r) in zip(y, d.iterrows()):
        c = r["color"] if "color" in d else color
        mk = r["marker"] if "marker" in d else marker
        if np.isfinite(r[lo]) and np.isfinite(r[hi]):
            ax.plot([r[lo], r[hi]], [yi, yi], color=c, lw=1.1, solid_capstyle="butt")
        ax.plot(r[x], yi, mk, color=c, ms=4.2, mec=c, mfc=c if r.get("filled", True) else "white")
    ax.set_yticks(y)
    ax.set_yticklabels(d.label)
    ax.set_ylim(-0.7, len(d) - 0.3)
    return y


# =============================================================================================== Figure 1
def figure1():
    att = pd.read_csv(TAB / "attrition.tsv", sep="\t")
    g = att[att.level == "gene pairs"].reset_index(drop=True)
    cov = J(TAB / "covariates.json")
    bn = J(TAB / "balanced_near.json")
    main = g.iloc[[0, 1, 3, 4, 7, 8]].copy()
    main["label"] = ["BioMart ortholog rows", "one-to-one ortholog pairs", "unambiguous joined pairs",
                     "both genes autosomal, protein-coding", "ERV fragment within 50 kb in both\nspecies (primary cohort)",
                     "marked ERV in both species"]
    side = pd.DataFrame({"label": ["callable on both ChIP tracks", "near control (2\u20135 kb) in both species",
                                   "non-overlapping windows", "GC- and mappability-balanced\nnear pairs",
                                   "near and far control (10\u201325 kb)", "short-gap outgroup subset"],
                         "n": [int(g.n[10]), int(g.n[9]), int(g.n[11]), bn["gene_pairs"], cov["far_control"]["gene_pairs"],
                               int(g.n[12])]})
    fr = att[att.level != "gene pairs"].copy()
    steps = ["RepeatMasker rows on autosomes", "LTR rows of ERV1, ERVK or ERVL", "at least 100 bp",
             "assigned to a unique nearest coding TSS (<100 kb, >2 kb from any start)", "within 50 kb",
             "with a matched near control", "marked (H3K27ac and H3K4me1 without H3K4me3), within 50 kb"]
    short = ["RepeatMasker rows, autosomes", "LTR class, ERV1 / ERVK / ERVL", "at least 100 bp",
             "assigned to one coding gene", "within 50 kb of its TSS", "with a near control", "marked"]
    fig = plt.figure(figsize=(7.2, 4.7))
    gs = fig.add_gridspec(2, 2, left=0.315, right=0.975, top=0.93, bottom=0.105, wspace=1.42, hspace=0.62)
    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])]
    for a, d, title in ((ax[0], main, "Gene pairs retained"), (ax[1], side, "Analysis subsets of the cohort")):
        y = np.arange(len(d))[::-1]
        a.plot(d.n, y, "o", color=INK, ms=4.5)
        a.hlines(y, 100, d.n, color="#C9C9C9", lw=0.8, zorder=0)
        for yi, n in zip(y, d.n):
            a.annotate(f"{int(n):,}", (n, yi), xytext=(5, 0), textcoords="offset points", va="center", fontsize=7)
        a.set_xscale("log"); a.set_xlim(100, 3e6); a.set_xticks([1e2, 1e3, 1e4, 1e5]); a.set_xticklabels(["100", "1k", "10k", "100k"]); a.minorticks_off()
        a.set_yticks(y); a.set_yticklabels(d.label); a.set_ylim(-0.6, len(d) - 0.4)
        a.set_xlabel("gene pairs"); a.set_title(title)
    a = ax[2]
    y = np.arange(len(steps))[::-1]
    rows = []
    for lev, col, mk, dy in (("human fragments", HUM, "o", 0.14), ("mouse fragments", MOU, "s", -0.14)):
        v = fr[fr.level == lev].set_index("step").n.reindex(steps).to_numpy()
        a.plot(v, y + dy, mk, color=col, ms=4.2, label=lev.split()[0])
        for yi, n in zip(y + dy, v):
            a.annotate(f"{int(n):,}", (n, yi), xytext=(5, 0), textcoords="offset points", va="center", fontsize=7, color=col)
        rows += [dict(panel="c", level=lev, step=s, n=int(n)) for s, n in zip(steps, v)]
    a.set_xscale("log"); a.set_xlim(1e3, 4e8); a.set_xticks([1e3, 1e5, 1e7]); a.set_xticklabels(["1k", "100k", "10M"]); a.minorticks_off()
    a.set_yticks(y); a.set_yticklabels(short); a.set_ylim(-0.6, len(steps) - 0.4)
    a.set_xlabel("RepeatMasker fragments"); a.set_title("ERV fragments retained")
    a.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.1)
    for a_, s_, dx in zip(ax, "abc", (-1.5, -1.5, -1.22)):
        panel_letter(a_, s_, dx=dx)
    src = pd.concat([main.assign(panel="a")[["panel", "label", "n"]], side.assign(panel="b"), pd.DataFrame(rows)])
    return save(fig, "fig1_flow", src)


# =============================================================================================== Figure 2
def figure2():
    aud, mod, ext = J(RUN / "audit.json"), J(RUN / "models.json"), J(RUN / "external.json")
    ref = pd.read_csv(TAB / "sensitivity_refits.tsv", sep="\t")
    tier = pd.read_csv(TAB / "ancestry_tiers.tsv", sep="\t")
    rows = [("Published families, 50 kb (benchmark)", aud["sensitivity"]["50000"], "benchmark")]
    names = {"main": "Primary screen, 50 kb", "window25": "25 kb window", "window100": "100 kb window",
             "no_expression_conditioning": "no expression stratum", "ac_without_me1_requirement": "H3K27ac without H3K4me1",
             "nonoverlap": "non-overlapping windows", "without_ZFP42": "without ZFP42"}
    rows += [(names[k], mod[k], "core") for k in names]
    rows += [("additional ChIP, H3K27ac", ext["ChIP H3K27ac"], "core"), ("additional ChIP, non-overlapping", ext["ChIP nonoverlap"], "core")]
    d = pd.DataFrame([dict(label=l, N=v["N"], both=v["both"], expected=v["expected"], est=v["OR"], lo=v["lo95"], hi=v["hi95"],
                           group=g) for l, v, g in rows])
    lab = {1: "fragments within 100 bp merged", 2: "modal coding-transcript TSS", 4: "H3K27ac peaks >10 kb removed",
           5: "no other coding TSS within 2 kb"}
    d2 = pd.DataFrame([dict(label=lab[i], N=r.N, both=r.both, expected=r.expected, est=r.OR, lo=r.lo95, hi=r.hi95, group="agent")
                       for i, r in ref.iterrows() if i in lab])
    t = tier.iloc[1]
    d3 = pd.DataFrame([dict(label="shared-ancestry fragments removed", N=t.N, both=t.both, expected=t.expected,
                            est=t.OR, lo=t.lo95, hi=t.hi95, group="agent")])
    d = pd.concat([d, d2, d3], ignore_index=True)
    d["color"] = d.group.map({"benchmark": CTL, "core": INK, "agent": ERV})
    d["marker"] = d.group.map({"benchmark": "D", "core": "o", "agent": "s"})
    ann = pd.read_csv(TAB / "annulus_models.tsv", sep="\t")
    cf = J(TAB / "covariates.json")["crossfit"]
    e = pd.DataFrame(dict(label=["original strata", "omit local activity", "opportunity bins alone",
                                 "annulus activity,\ndiscovery assay", "annulus activity,\nadditional ChIP"],
                          est=ann.excess_per_1000_reach100kb, lo=[json.loads(v)[0] for v in ann.interval_reach100kb],
                          hi=[json.loads(v)[1] for v in ann.interval_reach100kb], pairs=ann.pairs))
    e = pd.concat([e, pd.DataFrame([dict(label="cross-fitted penalised model\n(nine covariates)", est=cf["residual_product_per_1000"],
                                         lo=cf["interval"][0], hi=cf["interval"][1], pairs=cf["pairs"])])], ignore_index=True)
    cal = pd.read_csv(TAB / "null_calibration.tsv", sep="\t")
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(1, 2, left=0.305, right=0.975, top=0.925, bottom=0.50, width_ratios=[1.2, 1], wspace=0.85)
    g2 = fig.add_gridspec(1, 2, left=0.085, right=0.985, top=0.335, bottom=0.095, width_ratios=[1.15, 1], wspace=0.72)
    a = fig.add_subplot(gs[0, 0])
    y = forest(a, d)
    a.axvline(1, color="#B0462B", lw=0.9, ls=(0, (4, 3)), zorder=0)
    a.set_xscale("log"); a.set_xlim(0.35, 26); a.set_xticks([0.5, 1, 2]); a.set_xticklabels(["0.5", "1", "2"])
    a.minorticks_off()
    for yi, (_, r) in zip(y, d.iterrows()):
        a.annotate(f"{int(r.both)} / {r.expected:.1f}", (4.2, yi), va="center", fontsize=7, color="#444444")
    a.annotate("observed /\nexpected", (4.2, len(d) - 0.35), fontsize=7, color="#444444", va="bottom")
    a.set_ylim(-0.7, len(d) + 0.9)
    a.set_xlabel("conditional odds ratio\n(95% interval)", x=0.3); a.set_title("Joint marking exceeds the\nconditioned expectation")
    b = fig.add_subplot(gs[0, 1])
    forest(b, e, color=INK)
    b.axvline(0, color="#B0462B", lw=0.9, ls=(0, (4, 3)), zorder=0)
    b.set_xlim(-1, 15.5); b.set_xlabel("excess per 1,000 pairs\n(95% bootstrap interval)")
    b.set_title(f"Excess by conditioning\n(n = {int(e.pairs.iloc[0]):,} pairs)")
    c = fig.add_subplot(g2[0, 0])
    cc = cal[(cal.cohort == "primary") & (cal.scenario != "or2")]
    for k, (proc, mk, col) in enumerate((("screen/exact", "o", INK), ("screen/bootstrap", "s", ERV))):
        v = cc[cc.procedure == proc]
        c.plot(np.arange(len(v)) + (k - 0.5) * 0.16, 100 * v.rejection_rate, mk, color=col, ms=5,
               label={"screen/exact": "conditional test", "screen/bootstrap": "component bootstrap"}[proc])
    c.axhline(5, color="#888888", lw=0.8); c.axhline(7.5, color="#B0462B", lw=0.9, ls=(0, (4, 3)))
    c.annotate("nominal 5%", (-0.47, 5), xytext=(0, -8), textcoords="offset points", ha="left", fontsize=7, color="#555555")
    c.annotate("unreliable above 7.5%", (1.45, 7.5), xytext=(0, 2), textcoords="offset points", ha="right", fontsize=7, color="#B0462B")
    c.set_xticks([0, 1]); c.set_xticklabels(["mouse labels permuted\nwithin strata", "block-correlated marks,\nno cross-species link"])
    c.set_xlim(-0.5, 1.5); c.set_ylim(0, 10); c.set_ylabel("datasets rejected (%)")
    c.set_title(f"False-positive rate under two nulls\n({int(cc.n_sim.iloc[0]):,} simulated datasets each)")
    c.legend(loc="lower left", handletextpad=0.3, bbox_to_anchor=(0.0, 0.0), fontsize=7)
    dax = fig.add_subplot(g2[0, 1])
    dc = pd.read_csv(RUN / "delete_chr.tsv", sep="\t")
    dc["excess"] = dc.observed - dc.expected
    for k, (sp, col, mk) in enumerate((("h", HUM, "o"), ("m", MOU, "s"))):
        v = dc[dc.species == sp].excess.to_numpy()
        rng = np.random.default_rng(3)
        dax.plot(v, np.full(len(v), 1 - k) + rng.uniform(-0.13, 0.13, len(v)), mk, color=col, ms=3.6, alpha=0.85)
    dax.axvline(mod["main"]["both"] - mod["main"]["expected"], color=INK, lw=0.9)
    dax.axvline(0, color="#B0462B", lw=0.9, ls=(0, (4, 3)))
    dax.set_yticks([1, 0]); dax.set_yticklabels(["human chromosome\ndeleted", "mouse chromosome\ndeleted"]); dax.set_ylim(-0.6, 1.6)
    dax.set_xlim(-2, 45); dax.set_xlabel("observed minus expected joint count")
    dax.set_title("No single chromosome carries\nthe excess (41 deletions)")
    dax.annotate("all pairs", (mod["main"]["both"] - mod["main"]["expected"], 1.6), xytext=(2, -1), textcoords="offset points",
                 fontsize=7, va="top")
    for a_, s_, dx in ((a, "a", -1.12), (b, "b", -0.9), (c, "c", -0.2), (dax, "d", -0.52)):
        panel_letter(a_, s_, dx=dx)
    src = pd.concat([d.assign(panel="a").drop(columns=["color", "marker"]), e.assign(panel="b"),
                     cc.assign(panel="c")[["panel", "scenario", "procedure", "n_sim", "rejection_rate", "coverage"]],
                     dc.assign(panel="d")])
    return save(fig, "fig2_screen", src)


# =============================================================================================== Figure 3
def figure3():
    s = J(AUD / "specificity.json")
    sp = pd.read_csv(AUD / "specificity.tsv", sep="\t")
    val, cov, bn = J(AUD / "validation.json"), J(TAB / "covariates.json"), J(TAB / "balanced_near.json")
    ps = s["peak_sharing"]
    fig = plt.figure(figsize=(7.2, 6.9))
    gs = fig.add_gridspec(1, 2, left=0.105, right=0.985, top=0.93, bottom=0.515, width_ratios=[1.0, 2.75], wspace=1.36)
    g2 = fig.add_gridspec(1, 3, left=0.115, right=0.985, top=0.345, bottom=0.085, width_ratios=[0.8, 1.25, 0.95], wspace=0.62)
    a = fig.add_subplot(gs[0, 0])
    share = [100 * ps[k]["same_peak_in_each_mark"] / ps[k]["jointly_marked"] for k in "hm"]
    a.bar([0, 1], share, color=[HUM, MOU], width=0.6)
    for i, k in enumerate("hm"):
        a.annotate(f"{ps[k]['same_peak_in_each_mark']:,} of\n{ps[k]['jointly_marked']:,}", (i, share[i]), xytext=(0, 2),
                   textcoords="offset points", ha="center", va="bottom", fontsize=7)
    a.set_xticks([0, 1]); a.set_xticklabels(["human", "mouse"]); a.set_ylim(0, 128); a.set_yticks([0, 25, 50, 75, 100])
    a.set_ylabel("jointly marked position pairs\nwithin a single peak (%)")
    a.set_title("Near controls share\nthe ERV's peak")
    b = fig.add_subplot(gs[0, 1])
    lab = {"original": "original strata", "omit_activity": "omit local activity", "opportunities_only": "opportunity bins alone"}
    rows = []
    for adj in lab:
        for stat, col, mk in (("ERV", ERV, "o"), ("control", CTL, "s"), ("direct", INK, "D")):
            r = sp[(sp.adjustment == adj) & (sp.statistic == stat)].iloc[0]
            rows.append(dict(label=f"{lab[adj]} \u00b7 {'ERV \u2212 control' if stat == 'direct' else stat}", est=r.estimate, lo=r.lower,
                             hi=r.upper, color=col, marker=mk, pairs=s["n"], draws=10000))
    h = val["specificity"]["bootstrap"]
    rows.append(dict(label="original, 2,000 draws \u00b7 ERV \u2212 control", est=h["excess_per_1000"], lo=h["low"], hi=h["high"],
                     color=INK, marker="D", filled=False, pairs=h["rows"], draws=2000))
    rows.append(dict(label=f"balanced pairs (n = {bn['gene_pairs']:,}) \u00b7 ERV \u2212 control", est=bn["direct"]["per_1000"],
                     lo=bn["direct"]["interval"][0], hi=bn["direct"]["interval"][1], color=INK, marker="D", pairs=bn["gene_pairs"], draws=10000))
    fc = cov["far_control"]
    for key, name in (("ERV minus near control", "ERV \u2212 near"), ("ERV minus far control", "ERV \u2212 far"),
                      ("near minus far control", "near \u2212 far")):
        rows.append(dict(label=f"common support (n = {fc['gene_pairs']:,}) \u00b7 {name}", est=fc[key]["per_1000"], lo=fc[key]["interval"][0],
                         hi=fc[key]["interval"][1], color=FAR if "near minus" in key else INK, marker="^", pairs=fc["gene_pairs"], draws=10000))
    d = pd.DataFrame(rows)
    d["filled"] = d.get("filled", True).fillna(True)
    forest(b, d)
    b.axvline(0, color="#B0462B", lw=0.9, ls=(0, (4, 3)), zorder=0)
    b.set_xlim(-4.5, 16.5); b.set_xticks([0, 5, 10, 15])
    b.set_xlabel(f"excess jointly marked gene pairs per 1,000 (95% interval;\n{s['n']:,} pairs, bootstrap v1.1 with 10,000 draws, unless stated)", x=0.22)
    b.set_title("Gene-level matched differences")
    c = fig.add_subplot(g2[0, 0])
    loc = ps["localized"]
    dl = pd.DataFrame([dict(label=k if k != "direct" else "ERV \u2212\ncontrol", est=loc["estimates"][k]["per_1000"],
                            lo=loc["estimates"][k]["lower"], hi=loc["estimates"][k]["upper"], color=col, marker=mk)
                       for k, col, mk in (("ERV", ERV, "o"), ("control", CTL, "s"), ("direct", INK, "D"))])
    forest(c, dl)
    c.axvline(0, color="#B0462B", lw=0.9, ls=(0, (4, 3)), zorder=0)
    c.set_xlim(-1, 2.2); c.set_xlabel("excess per 1,000 pairs")
    c.set_title(f"Localized outcome\n({loc['counts']['ERV']['both']} vs {loc['counts']['control']['both']} joint hits)")
    e = fig.add_subplot(g2[0, 1])
    z = np.load(TAB / "null_calibration_draws.npz")
    cal = pd.read_csv(TAB / "null_calibration.tsv", sep="\t")
    obs = float(sp[(sp.adjustment == "original") & (sp.statistic == "direct")].estimate.iloc[0])
    sh, sw = z["matched_shared_direct"], z["matched_shared_swap_direct"]
    bins = np.linspace(-4, 6, 41)
    e.hist(sw, bins=bins, color="#BDBDBD", label="exchangeable arms")
    e.hist(sh, bins=bins, histtype="step", color=ERV, lw=1.3, label="observed prevalences")
    top = e.get_ylim()[1]
    e.vlines(obs, 0, top, color=INK, lw=1.1)
    e.annotate(f"observed\n{obs:+.2f}", (obs, top), xytext=(3, -2), textcoords="offset points", va="top", fontsize=7)
    e.set_xlabel("ERV \u2212 control per 1,000,\nsimulated shared regional effect"); e.set_ylabel("simulated datasets")
    e.set_title("Shared regional effect, equal\nresponse of both arms\n(1,000 datasets each)")
    e.set_ylim(0, top * 1.5)
    e.legend(loc="upper left", fontsize=7, handlelength=1.2, borderaxespad=0.1)
    f = fig.add_subplot(g2[0, 2])
    ct = J(RUN / "contrast.json")
    for k, (q, col, mk) in enumerate((("h", HUM, "o"), ("m", MOU, "s"))):
        v = np.array(list(ct[q]["by_chrom"].values()))
        f.plot(v, np.full(len(v), 1 - k) + np.random.default_rng(5).uniform(-0.13, 0.13, len(v)), mk, color=col, ms=3.6, alpha=0.85)
        f.plot([ct[q]["low"], ct[q]["high"]], [1 - k - 0.3] * 2, color=col, lw=1.1)
    f.axvline(ct["per_1000"], color=INK, lw=0.9); f.axvline(0, color="#B0462B", lw=0.9, ls=(0, (4, 3)))
    f.set_yticks([1, 0]); f.set_yticklabels(["human\nchromosome\ndeleted", "mouse\nchromosome\ndeleted"]); f.set_ylim(-0.7, 1.6)
    f.set_xlim(-1, 4.3); f.set_xlabel("ERV \u2212 control per 1,000")
    f.set_title("Chromosome deletion\n(bars: jackknife\nranges)")
    for a_, t, dx in ((a, "a", -0.6), (b, "b", -0.8), (c, "c", -0.62), (e, "d", -0.3), (f, "e", -0.62)):
        panel_letter(a_, t, dx=dx)
    src = pd.concat([pd.DataFrame([dict(panel="a", species=k, **{x: ps[k][x] for x in ("matched_positions", "jointly_marked",
                                                                                         "same_peak_in_each_mark", "median_ac_width_bp")}) for k in "hm"]),
                     d.assign(panel="b").drop(columns=["color", "marker"]), dl.assign(panel="c").drop(columns=["color", "marker"]),
                     cal[cal.cohort == "matched"].assign(panel="d"),
                     pd.DataFrame([dict(panel="e", species=q, chromosome=c_, delete_value=v) for q in "hm" for c_, v in ct[q]["by_chrom"].items()])])
    return save(fig, "fig3_specificity", src)


# =============================================================================================== Figure 4
def figure4():
    bs = pd.read_csv(TAB / "branch_support.tsv", sep="\t")
    al = bs[bs.by == "all"].set_index("species")
    tier = pd.read_csv(TAB / "ancestry_tiers.tsv", sep="\t")
    anc = J(TAB / "ancestry.json")
    fig = plt.figure(figsize=(7.2, 7.0))
    gs = fig.add_gridspec(1, 2, left=0.175, right=0.985, top=0.945, bottom=0.60, width_ratios=[1.1, 1], wspace=0.78)
    g2 = fig.add_gridspec(1, 2, left=0.315, right=0.985, top=0.335, bottom=0.095, width_ratios=[1.35, 1], wspace=0.42)
    a = fig.add_subplot(gs[0, 0])
    names = {"h": ["macaque", "marmoset", "mouse", "dog"], "m": ["rat", "squirrel", "human", "dog"]}
    col = {"P": "#1F5F8B", "E": "#E0A422", "D": "#8C6BB1", "U": "#D4D4D4"}
    lab = {"P": "orthologous sequence present", "E": "callable empty site", "D": "different occupied interval", "U": "unknown"}
    y, ticks, rows = 0, [], []
    for sp in "hm":
        for role, nm in zip(("close", "deep", "other", "out"), names[sp]):
            left = 0
            for stt in "PEDU":
                v = 100 * al.loc[sp, f"{role}_{stt}"] / al.loc[sp, "fragments"]
                a.barh(y, v, left=left, color=col[stt], height=0.72, label=lab[stt] if y == 0 else None)
                rows.append(dict(panel="a", species=sp, genome=nm, state=stt, fragments=int(al.loc[sp, f"{role}_{stt}"])))
                left += v
            ticks.append(f"{'human' if sp == 'h' else 'mouse'} \u2192 {nm}")
            y -= 1
        y -= 0.5
    a.set_yticks([0, -1, -2, -3, -4.5, -5.5, -6.5, -7.5]); a.set_yticklabels(ticks); a.set_xlim(0, 100)
    a.set_xlabel(f"eligible fragments (%; human {int(al.loc['h', 'fragments']):,}, mouse {int(al.loc['m', 'fragments']):,})")
    a.set_title("Ancestry state of each fragment")
    a.legend(loc="upper center", bbox_to_anchor=(0.3, -0.2), ncol=2, fontsize=7, handlelength=1, columnspacing=1)
    b = fig.add_subplot(gs[0, 1])
    sc = [("gain1", "gain = loss"), ("gain2", "gain = 2 losses"), ("gain5", "gain = 5 losses"), ("precise_loss_costly", "loss = 5 gains\n(post hoc)")]
    c2 = {"post_split_gain": "#E0A422", "pre_split_presence": "#1F5F8B", "unresolved": "#D4D4D4"}
    l2 = {"post_split_gain": "gain after primate\u2013rodent split", "pre_split_presence": "present before the split", "unresolved": "unresolved"}
    y, ticks = 0, []
    for sp in "hm":
        for key, nm in sc:
            left = 0
            for cls in c2:
                v = 100 * al.loc[sp, f"{key}_{cls}"] / al.loc[sp, "fragments"]
                b.barh(y, v, left=left, color=c2[cls], height=0.72, label=l2[cls] if y == 0 else None)
                rows.append(dict(panel="b", species=sp, scenario=key, state=cls, fragments=int(al.loc[sp, f"{key}_{cls}"])))
                left += v
            ticks.append(f"{'human' if sp == 'h' else 'mouse'}: {nm}")
            y -= 1
        y -= 0.5
    b.set_yticks([0, -1, -2, -3, -4.5, -5.5, -6.5, -7.5]); b.set_yticklabels(ticks); b.set_xlim(0, 25)
    b.set_xlabel("eligible fragments (%)\n(axis cut at 25%)")
    b.set_title("Parsimony placement")
    b.legend(loc="upper center", bbox_to_anchor=(0.3, -0.27), ncol=1, fontsize=7, handlelength=1)
    c = fig.add_subplot(g2[0, 0])
    t = tier.copy()
    t["label"] = ["all eligible fragments", "shared-ancestry evidence removed", "shared-ancestry evidence only",
                  "empty site in the other lineage", "post-split gain, gain = loss", "post-split gain, gain = 2 losses",
                  "post-split gain, gain = 5 losses", "post-split gain, loss = 5 gains"]
    yy = np.arange(len(t))[::-1]
    for yi, (_, r) in zip(yy, t.iterrows()):
        if np.isfinite(r.OR) if "OR" in r and r.OR == r.OR else False:
            c.plot([r.lo95, r.hi95], [yi, yi], color=INK, lw=1.1); c.plot(r.OR, yi, "o", color=INK, ms=4.2)
            c.annotate(f"{int(r.both)} / {r.expected:.1f} of {int(r.N):,}", (5.2, yi), va="center", fontsize=7, color="#444444")
        else:
            n = 0 if not np.isfinite(r.N) else int(r.N)
            c.annotate(f"not estimable: {n} pairs, {0 if not np.isfinite(r.both) else int(r.both)} jointly marked", (1.25, yi),
                       va="center", fontsize=7, color="#444444")
    c.axvline(1, color="#B0462B", lw=0.9, ls=(0, (4, 3)), zorder=0)
    c.set_xscale("log"); c.set_xlim(0.3, 60); c.set_xticks([0.5, 1, 2, 4]); c.set_xticklabels(["0.5", "1", "2", "4"]); c.minorticks_off()
    c.set_yticks(yy); c.set_yticklabels(t.label); c.set_ylim(-0.6, len(t) - 0.4)
    c.set_xlabel("conditional odds ratio (95% interval)", x=0.3); c.set_title("Screen on mark-blind evidence tiers")
    d = fig.add_subplot(g2[0, 1])
    cat = anc["categories"]["gain1"]
    vals = [cat.get("same ancestral sequence", 0), cat.get("separate gains supported", 0), cat.get("unresolved", 0)]
    labs = ["same\nancestral\nsequence", "separate\ngains\nsupported", "unresolved"]
    d.bar(range(3), vals, color=["#1F5F8B", "#E0A422", "#D4D4D4"], width=0.62)
    for i, v in enumerate(vals):
        d.annotate(str(v), (i, v), xytext=(0, 2), textcoords="offset points", ha="center", fontsize=7.5)
    if vals[1] == 0:
        d.plot([0.69, 1.31], [0, 0], color="#E0A422", lw=2.5, solid_capstyle="butt")
    d.set_xticks(range(3)); d.set_xticklabels(labs); d.set_ylabel("jointly marked gene pairs"); d.set_ylim(0, max(vals) * 1.15)
    d.set_title(f"Marked elements of the\n{anc['joint_pairs']} jointly marked pairs")
    for a_, s_, dx in ((a, "a", -0.52), (b, "b", -0.7), (c, "c", -0.9), (d, "d", -0.3)):
        panel_letter(a_, s_, dx=dx)
    src = pd.concat([pd.DataFrame(rows), t.assign(panel="c"), pd.DataFrame(dict(panel="d", category=labs, gene_pairs=vals))])
    return save(fig, "fig4_ancestry", src)


FIGS = dict(fig1=figure1, fig2=figure2, fig3=figure3, fig4=figure4)
