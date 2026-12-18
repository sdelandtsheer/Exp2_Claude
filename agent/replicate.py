"""Work order 5A.1-5A.3. Independent replication of the annotation, the opportunity cohort and the primary
statistic from the raw cached inputs, followed by the declared sensitivity variants.

Outputs (final/tables): replication.json, attrition.tsv, audit_records_{h,m}.tsv, sensitivity_refits.tsv.
Run: python agent/replicate.py      (reads only cache/ and the completed core run; no network)
"""
import gzip
import hashlib
import itertools
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))     # sibling module, whatever the interpreter's path mode

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from common import (CACHE, ERV_FAMILIES, MARKS, OUT, RUN, Cover, chrom_sizes, conditional_test, dump,
                    excess_per_1000, read_gtf, read_peaks, read_rmsk, stratum_table)

SEED = 260616
BIG = np.iinfo(np.int64).max
_cache = {}


# ------------------------------------------------------------------------------------------- annotation
def gene_model(gtf, sizes, tss_mode="gene"):
    """Coding genes with one representative TSS, and every gene or transcript start (promoter exclusion).

    tss_mode 'gene': outer gene boundary (the core's rule). 'transcript': the start shared by the largest
    number of protein-coding transcripts of the gene, ties resolved to the most upstream start; this
    representative was declared before any refit and does not use chromatin data.
    """
    g = gtf[gtf.chrom.isin(list(sizes))].copy()
    g["tss"] = np.where(g.strand == "+", g.start, g.end - 1)
    promoters = {c: np.unique(x.tss.to_numpy()) for c, x in g.groupby("chrom")}
    coding = g[(g.feature == "gene") & g.coding_gene][["gene", "chrom", "tss", "strand"]].copy()
    assert coding.gene.is_unique
    if tss_mode == "transcript":
        tx = g[(g.feature == "transcript") & g.coding_tx & g.gene.isin(coding.gene)]
        k = tx.groupby(["gene", "strand", "tss"]).size().rename("k").reset_index()
        k["up"] = np.where(k.strand == "+", k.tss, -k.tss)
        k = k.sort_values(["gene", "k", "up"], ascending=[True, False, True]).drop_duplicates("gene")
        coding = coding.merge(k[["gene", "tss"]].rename(columns={"tss": "alt"}), on="gene", how="left")
        coding["tss"] = coding.alt.fillna(coding.tss).astype(np.int64)
        coding = coding.drop(columns="alt")
    return coding.reset_index(drop=True), promoters


def make_assigner(coding, promoters):
    """Nearest-coding-TSS assignment with the core's exclusions: equal-distance ties, a TSS shared by two
    coding genes, a distance of 100 kb or more, or any annotated start within 2 kb of the point."""
    idx = {}
    for c, x in coding.groupby("chrom"):
        t = x.groupby("tss").gene.agg(["first", "size"])
        genes = np.where(t["size"].to_numpy() == 1, t["first"].to_numpy(), None)
        idx[c] = (t.index.to_numpy(np.int64), genes, promoters[c])

    def assign(c, x):
        coords, genes, pro = idx[c]
        x = np.asarray(x, np.int64)
        n, i = len(coords), np.searchsorted(coords, x, "left")
        L, R = np.clip(i - 1, 0, n - 1), np.clip(i, 0, n - 1)
        dl = np.where(i > 0, np.abs(x - coords[L]), BIG)
        dr = np.where(i < n, np.abs(coords[R] - x), BIG)
        t, d = np.where(dr < dl, R, L), np.minimum(dl, dr)
        j, m = np.searchsorted(pro, x, "left"), len(pro)
        pdist = np.minimum(np.where(j > 0, x - pro[np.clip(j - 1, 0, m - 1)], BIG),
                           np.where(j < m, pro[np.clip(j, 0, m - 1)] - x, BIG))
        g = genes[t]
        ok = (dl != dr) & (d < 100000) & (pdist > 2000) & np.array([v is not None for v in g], bool)
        return g, d, ok

    return assign


def merge_fragments(erv):
    """Join consecutive ERV rows with the same repeat name and strand separated by at most 100 bp."""
    e = erv.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    same = ((e.chrom == e.chrom.shift()) & (e.name.astype(str) == e.name.astype(str).shift())
            & (e.strand.astype(str) == e.strand.astype(str).shift()) & (e.start - e.end.shift() <= 100))
    e["grp"] = (~same).cumsum()
    e["w"] = (e.end - e.start) * e["div"]
    e["len"] = e.end - e.start
    m = e.groupby("grp").agg(chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"),
                             strand=("strand", "first"), name=("name", "first"), fam=("fam", "first"),
                             w=("w", "sum"), len=("len", "sum"), parts=("len", "size"))
    m["div"] = np.rint(m.w / m.len).astype(int)
    return m.drop(columns=["w", "len"]).reset_index(drop=True)


def annotate(sp, tss_mode="gene", merge=False, call="midpoint", max_ac_width=None):
    """Eligible ERV fragments with gene assignment and chromatin calls, and the nonrepeat activity points."""
    sizes = chrom_sizes(sp)
    if ("gtf", sp) not in _cache:
        _cache["gtf", sp] = read_gtf(sp)
        rm = read_rmsk(sp, sizes)
        _cache["rmsk", sp] = rm
        _cache["rep", sp] = {c: Cover(x[["start", "end"]].to_numpy()) for c, x in rm.groupby("chrom")}
        _cache["erv", sp] = rm[(rm.cls == "LTR") & rm.fam.isin(ERV_FAMILIES)].copy()
        _cache["n_rmsk", sp] = len(rm)
    coding, promoters = gene_model(_cache["gtf", sp], sizes, tss_mode)
    assign = make_assigner(coding, promoters)
    peaks = {m: read_peaks(CACHE / f"{sp}{m}", sizes) for m in MARKS}
    dropped = 0
    if max_ac_width:
        for c, iv in peaks["H3K27ac"].items():
            keep = (iv[:, 1] - iv[:, 0]) <= max_ac_width
            dropped += int((~keep).sum())
            peaks["H3K27ac"][c] = iv[keep]
    empty = np.zeros((0, 2), np.int64)
    cov = {m: {c: Cover(peaks[m].get(c, empty)) for c in sizes} for m in MARKS}
    erv = _cache["erv", sp]
    n_class = len(erv)
    if merge:
        erv = merge_fragments(erv)
    erv = erv[(erv.end - erv.start) >= 100].copy()
    n_len = len(erv)
    erv["mid"] = (erv.start + erv.end - 1) // 2
    parts = []
    for c, x in erv.groupby("chrom"):
        g, d, ok = assign(c, x.mid.to_numpy())
        x = x[ok].assign(gene=g[ok], dist=d[ok])
        if call == "midpoint":
            ac, me1, me3 = (cov[m][c].contains(x.mid.to_numpy()) for m in MARKS)
        else:                                            # at least half of the fragment's bases inside peaks
            a, b = x.start.to_numpy(), x.end.to_numpy()
            ac, me1, me3 = (cov[m][c].covered(a, b) * 2 >= (b - a) for m in MARKS)
        parts.append(x.assign(ac=ac.astype(int), me1=me1.astype(int), me3=me3.astype(int),
                              active=(ac & me1 & ~me3).astype(int)))
    erv = pd.concat(parts, ignore_index=True)
    bg = []
    for c in sizes:
        iv = peaks["H3K27ac"].get(c, empty)
        pts = np.unique((iv[:, 0] + iv[:, 1] - 1) // 2)
        keep = ~_cache["rep", sp][c].contains(pts) & cov["H3K4me1"][c].contains(pts) & ~cov["H3K4me3"][c].contains(pts)
        g, d, ok = assign(c, pts[keep])
        bg.append(pd.DataFrame({"gene": g[ok], "chrom": c, "pos": pts[keep][ok], "dist": d[ok]}))
    info = dict(rmsk_rows=_cache["n_rmsk", sp], erv_class_rows=n_class, erv_ge100=n_len, assigned=len(erv),
                within_50kb=int((erv.dist < 50000).sum()), active=int(erv.active.sum()),
                ac_peaks_dropped=dropped)
    return dict(coding=coding, erv=erv, bg=pd.concat(bg, ignore_index=True), info=info)


def cohort(pairs, ann, window=50000):
    """One row per unambiguous ortholog pair with at least one eligible fragment inside the window in both
    species: opportunity count, any marked fragment, nonrepeat activity count, expression and the stratum."""
    rec = pairs[["h", "m", "hname", "hexpr", "mexpr"]].rename(columns={"hname": "symbol"}).copy()
    for sp in "hm":
        a = ann[sp]
        cg = a["coding"].set_index("gene")
        rec = rec[rec[sp].isin(cg.index)].copy()
        e = a["erv"][a["erv"].dist < window].groupby("gene").active.agg(["size", "max"])
        b = a["bg"][a["bg"].dist < window].groupby("gene").size()
        rec[sp + "chr"], rec[sp + "tss"] = rec[sp].map(cg.chrom), rec[sp].map(cg.tss)
        rec[sp + "n"], rec[sp + "pos"] = rec[sp].map(e["size"]), rec[sp].map(e["max"])
        rec[sp + "bg"] = rec[sp].map(b).fillna(0).astype(int)
    rec = rec.dropna(subset=["hn", "mn"]).copy()
    code = []
    for sp in "hm":
        rec[sp + "n"], rec[sp + "pos"] = rec[sp + "n"].astype(int), rec[sp + "pos"].astype(int)
        code += [np.select([rec[sp + "n"] == 1, rec[sp + "n"] <= 4], ["0", "1"], "2"),
                 (rec[sp + "bg"] > 0).astype(int).astype(str), (rec[sp + "expr"] > -1).astype(int).astype(str)]
    rec["stratum"] = ["".join(t) for t in zip(*code)]
    return rec.reset_index(drop=True)


def fit(rec):
    t = conditional_test(stratum_table(rec))
    code = pd.factorize(rec.stratum)[0]
    t["excess_per_1000"] = float(excess_per_1000(code, np.ones(len(rec)), rec.hpos.to_numpy(float),
                                                 rec.mpos.to_numpy(float)))
    return t


# ----------------------------------------------------------------------- enumeration of small tables
def brute(groups, theta=1.0):
    """Probability of each total overlap, by listing every placement of the mouse positives in each stratum
    (human positives are the first `a` items) under a common odds ratio `theta`."""
    dist = {0: 1.0}
    for n, a, b in groups:
        c = Counter(sum(i < a for i in s) for s in itertools.combinations(range(n), b))
        w = {k: v * theta ** k for k, v in c.items()}
        tot = sum(w.values())
        new = Counter()
        for k0, p0 in dist.items():
            for k1, w1 in w.items():
                new[k0 + k1] += p0 * w1 / tot
        dist = dict(new)
    return dist


def enumeration_checks():
    """Degenerate, rare and noncentral examples: tails and odds ratio against full enumeration."""
    cases = {"degenerate": ([(4, 0, 2)], 0), "rare": ([(12, 1, 2), (10, 1, 1), (9, 2, 1)], 1),
             "noncentral": ([(8, 4, 4), (7, 3, 4), (9, 5, 3)], 9), "central": ([(8, 4, 4), (6, 3, 3)], 3)}
    out = {}
    for name, (groups, k) in cases.items():
        d = brute(groups)
        tab = pd.DataFrame([(n, a, b, 0) for n, a, b in groups], columns=["N", "H", "M", "both"])
        tab.loc[0, "both"] = k                           # only the total enters the statistic
        got = conditional_test(tab)
        up, dn = sum(p for j, p in d.items() if j >= k), sum(p for j, p in d.items() if j <= k)
        diff = max(abs(got["p_enrich"] - up), abs(got["p_deplete"] - dn))
        ref = None
        if len(d) > 1 and min(d) < k < max(d):
            ref = float(np.exp(brentq(lambda t: sum(j * p for j, p in brute(groups, np.exp(t)).items()) - k, -16, 16,
                                      xtol=1e-13)))
        or_diff = None if ref is None else abs(ref - got["OR"])
        assert diff < 1e-7 and (or_diff is None or or_diff < 1e-5), name
        if name == "degenerate":
            assert got["OR"] is None
        out[name] = dict(observed=k, support=[min(d), max(d)], max_tail_difference=diff, OR_enumerated=ref,
                         OR_model=got["OR"], OR_difference=or_diff)
    return out


# -------------------------------------------------------------------------------------------- main
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rep = {"enumeration": enumeration_checks()}
    pairs = pd.read_csv(RUN / "unique_pairs.tsv", sep="\t")
    base = {sp: annotate(sp) for sp in "hm"}

    # 1. fragment tables against the core run, row for row
    for sp in "hm":
        mine = base[sp]["erv"].rename(columns={"fam": "clade", "div": "divergence"})
        cols = ["gene", "chrom", "start", "end", "dist", "name", "clade", "divergence", "ac", "me1", "me3", "active"]
        core = pd.read_csv(RUN / f"{sp}_distal_erv.tsv", sep="\t")
        a = mine[cols].astype({"name": str, "clade": str}).sort_values(["chrom", "start", "end"]).reset_index(drop=True)
        b = core[cols].sort_values(["chrom", "start", "end"]).reset_index(drop=True)
        rep[f"{sp}_fragments"] = dict(independent=len(a), core=len(b), identical=bool(a.equals(b.astype(a.dtypes))),
                                      **base[sp]["info"])
        # deterministic audit sample: 100 records, order fixed by a hash that ignores chromatin calls
        key = [hashlib.sha256(f"{SEED}|{g}|{s}".encode()).hexdigest() for g, s in zip(mine.gene, mine.start)]
        pick = mine.assign(_k=key).sort_values("_k").head(100).drop(columns="_k")
        chk = pick.merge(core, on=["chrom", "start", "end"], suffixes=("", "_core"), how="left")
        chk["agree"] = (chk.gene == chk.gene_core) & (chk.dist == chk.dist_core) & (chk.active == chk.active_core) \
            & (chk.ac == chk.ac_core) & (chk.me1 == chk.me1_core) & (chk.me3 == chk.me3_core)
        chk[["gene", "chrom", "start", "end", "strand", "name", "clade", "divergence", "mid", "dist", "ac", "me1",
             "me3", "active", "gene_core", "dist_core", "active_core", "agree"]].to_csv(
            OUT / f"audit_records_{sp}.tsv", sep="\t", index=False)
        rep[f"{sp}_audit_100"] = dict(records=len(chk), agree=int(chk.agree.sum()),
                                      strands=chk.strand.astype(str).value_counts().to_dict())

    # 2. cohort and primary statistic against the core run
    rec = cohort(pairs, base)
    core = pd.read_csv(RUN / "opportunities.tsv", sep="\t", dtype={"stratum": str})
    cmp = rec.merge(core, on=["h", "m"], suffixes=("", "_core"), how="outer", indicator=True)
    same = bool((cmp._merge == "both").all() and all((cmp[c] == cmp[c + "_core"]).all()
                                                     for c in ["hn", "hbg", "hpos", "mn", "mbg", "mpos", "stratum"]))
    main_fit = fit(rec)
    saved = pd.read_json(RUN / "models.json")["main"]
    strata = pd.read_csv(RUN / "strata.tsv", sep="\t", dtype={"stratum": str})
    rep["cohort"] = dict(independent_rows=len(rec), core_rows=len(core), identical=same, fit=main_fit,
                         sum_over_strata_expected=float(strata.expected.sum()),
                         sum_over_strata_both=int(strata.both.sum()),
                         difference_expected=abs(main_fit["expected"] - saved["expected"]),
                         difference_p_enrich=abs(main_fit["p_enrich"] - saved["p_enrich"]),
                         difference_OR=abs(main_fit["OR"] - saved["OR"]),
                         difference_lo=abs(main_fit["lo95"] - saved["lo95"]),
                         difference_hi=abs(main_fit["hi95"] - saved["hi95"]),
                         difference_power=abs(main_fit["power_OR2"] - saved["power_OR2"]))
    assert same and rep["cohort"]["difference_expected"] < 1e-7 and rep["cohort"]["difference_p_enrich"] < 1e-7 \
        and rep["cohort"]["difference_OR"] < 1e-5

    # 3. sensitivity variants (each changes one rule; none was chosen after seeing its result)
    rows = [dict(variant="baseline (independent implementation)", **main_fit)]

    def add(label, ann, r=None, **extra):
        r = cohort(pairs, ann) if r is None else r
        rows.append(dict(variant=label, **fit(r), **extra))
        return r

    merged = {sp: annotate(sp, merge=True) for sp in "hm"}
    add("adjacent same-name same-strand fragments within 100 bp merged", merged,
        h_fragments=merged["h"]["info"]["assigned"], m_fragments=merged["m"]["info"]["assigned"])
    add("modal protein-coding transcript start as TSS", {sp: annotate(sp, tss_mode="transcript") for sp in "hm"})
    half = {sp: annotate(sp, call="overlap") for sp in "hm"}
    flips = {}
    for sp in "hm":
        a, b = base[sp]["erv"], half[sp]["erv"]
        assert (a.start.to_numpy() == b.start.to_numpy()).all()
        w = (a.dist < 50000).to_numpy()
        flips[sp + "_midpoint_only"] = int(((a.active == 1) & (b.active == 0)).to_numpy()[w].sum())
        flips[sp + "_overlap_only"] = int(((a.active == 0) & (b.active == 1)).to_numpy()[w].sum())
        flips[sp + "_both"] = int(((a.active == 1) & (b.active == 1)).to_numpy()[w].sum())
    add("marks called by at least 50% interval overlap", half, **flips)
    narrow = {sp: annotate(sp, max_ac_width=10000) for sp in "hm"}
    add("H3K27ac peaks wider than 10 kb removed", narrow, h_peaks_removed=narrow["h"]["info"]["ac_peaks_dropped"],
        m_peaks_removed=narrow["m"]["info"]["ac_peaks_dropped"])
    near = {}
    for sp in "hm":                                       # coding TSSs with another coding TSS within 2 kb
        cg = base[sp]["coding"].sort_values(["chrom", "tss"])
        d1 = (cg.tss - cg.groupby("chrom").tss.shift()).abs()
        d2 = (cg.groupby("chrom").tss.shift(-1) - cg.tss).abs()
        near[sp] = set(cg.gene[(np.fmin(d1, d2) <= 2000).to_numpy()])
    keep = ~rec.h.isin(near["h"]) & ~rec.m.isin(near["m"])
    add("gene pairs with another coding TSS within 2 kb removed", None, rec[keep].reset_index(drop=True),
        pairs_removed=int((~keep).sum()))
    pd.DataFrame(rows).to_csv(OUT / "sensitivity_refits.tsv", sep="\t", index=False)

    # 4. attrition from the source tables to each analysed cohort
    with gzip.open(CACHE / "orth", "rt", encoding="latin1") as f:
        o = pd.read_csv(f, sep="\t", usecols=["Gene stable ID", "Mouse gene stable ID"]).fillna("")
    o.columns = ["h", "m"]
    c1, c2 = o.h.map(o.h.value_counts()), o.m.map(o.m.value_counts())
    one = o[(o.h != "") & (o.m != "") & (c1 == 1) & (c2 == 1)]
    nh = pd.read_csv(CACHE / "hrna", sep="\t", encoding="latin1", usecols=["ID"], compression="gzip").ID.value_counts()
    nm = pd.read_csv(CACHE / "mrna", sep="\t", encoding="latin1", usecols=["ID"], compression="gzip").ID.value_counts()
    joined = int((one.h.map(nh).fillna(0) * one.m.map(nm).fillna(0)).sum())
    coding = {sp: set(base[sp]["coding"].gene) for sp in "hm"}
    win = {sp: set(base[sp]["erv"].gene[base[sp]["erv"].dist < 50000]) for sp in "hm"}
    mt = {sp: set(pd.read_csv(RUN / f"{sp}_matches.tsv", sep="\t", usecols=["gene"]).gene) for sp in "hm"}
    both_coding = pairs[pairs.h.isin(coding["h"]) & pairs.m.isin(coding["m"])]
    models = pd.read_json(RUN / "models.json")
    steps = [("BioMart ortholog rows", len(o)), ("one-to-one ortholog identifiers", len(one)),
             ("joined expression rows (source multiplicity kept)", joined),
             ("unambiguous joined pairs", len(pairs)),
             ("both genes autosomal protein-coding in GENCODE v38 / M25", len(both_coding)),
             ("human gene has an eligible ERV fragment within 50 kb", int(both_coding.h.isin(win["h"]).sum())),
             ("mouse gene has an eligible ERV fragment within 50 kb", int(both_coding.m.isin(win["m"]).sum())),
             ("two-sided opportunity cohort (primary)", len(rec)),
             ("jointly marked (primary observed count)", int((rec.hpos * rec.mpos).sum())),
             ("matched near control in both species", int((rec.h.isin(mt["h"]) & rec.m.isin(mt["m"])).sum())),
             ("callable on both additional ChIP tracks", len(pd.read_csv(RUN / "external_pairs.tsv", sep="\t"))),
             ("non-overlapping 50 kb windows (deterministic thinning)", int(models["nonoverlap"]["N"])),
             ("two-sided short-gap eligibility", len(pd.read_csv(RUN / "flank_cohort.tsv", sep="\t")))]
    att = pd.DataFrame(steps, columns=["step", "gene_pairs"])
    att.insert(0, "level", "gene pairs")
    frag = []
    for sp in "hm":
        i, e = base[sp]["info"], base[sp]["erv"]
        og = pd.read_csv(RUN / f"{sp}_outgroup.tsv", sep="\t", usecols=["outgroup"]).outgroup.value_counts()
        w = e[e.dist < 50000]
        frag += [(sp, "RepeatMasker rows on autosomes", i["rmsk_rows"]),
                 (sp, "LTR rows of ERV1, ERVK or ERVL", i["erv_class_rows"]),
                 (sp, "at least 100 bp", i["erv_ge100"]),
                 (sp, "assigned to a unique nearest coding TSS (<100 kb, >2 kb from any start)", i["assigned"]),
                 (sp, "within 50 kb", len(w)), (sp, "in a cohort gene", int(w.gene.isin(rec[sp]).sum())),
                 (sp, "with a matched near control", len(pd.read_csv(RUN / f"{sp}_matches.tsv", sep="\t"))),
                 (sp, "marked (H3K27ac and H3K4me1 without H3K4me3), within 50 kb", int(w.active.sum()))]
        frag += [(sp, f"outgroup screen: {k}", int(v)) for k, v in og.items()]
    fr = pd.DataFrame(frag, columns=["level", "step", "gene_pairs"]).rename(columns={"gene_pairs": "n"})
    fr["level"] = fr.level.map({"h": "human fragments", "m": "mouse fragments"})
    pd.concat([att.rename(columns={"gene_pairs": "n"}), fr]).to_csv(OUT / "attrition.tsv", sep="\t", index=False)

    # 5. the original twelve identifiers
    pub = pd.read_csv(RUN / "published_overlap.tsv", sep="\t")
    rep["benchmark"] = dict(rows=len(pub), ZFP42=bool((pub.hname == "ZFP42").any()),
                            in_unambiguous_pairs=int(pub.h.isin(pairs.h).sum()),
                            in_primary_cohort=int(pub.h.isin(rec.h).sum()),
                            jointly_marked_in_primary=int(pub.h.isin(rec.h[(rec.hpos * rec.mpos) == 1]).sum()),
                            symbols=sorted(pub.hname))
    dump(OUT / "replication.json", rep)
    print(pd.DataFrame(rows)[["variant", "N", "H", "M", "both", "expected", "OR", "lo95", "hi95", "p_two",
                              "excess_per_1000"]].round(4).to_string())
    print({k: v for k, v in rep.items() if k != "cohort"})
    print({k: v for k, v in rep["cohort"].items() if k != "fit"})
    print(att.to_string())


if __name__ == "__main__":
    sys.exit(main())
