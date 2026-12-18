"""Work order 5A.4 (covariates and balance), 4.6.1 (farther nonrepeat comparator), 4.6.2 (background measured
in flanking annuli) and the cross-fitted sensitivity model of 5B.

All matching is blind to chromatin calls: marks are read only after the comparator positions are fixed.
Exploratory calipers, frozen before scoring: TSS distance within 5 kb, GC fraction within 0.05, mappability
within 0.05. GC, N content and mappability are means over the 500-bp window of ten 50-bp bins around a point.
Mappability: human, Umap k50 multi-read track on hg38; mouse, CRG 50-mer alignability on mm9 read at the
mm10ToMm9 lift of the point (no mm10 track is available on the permitted hosts). The CUT&Tag read length was
not verified, so k = 50 is a declared approximation; scales are compared within a genome only.
Seed 20261216. Run: python agent/covariates.py
"""
import gzip
import hashlib
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
import py2bit
import pyBigWig
from scipy.special import expit

import replicate as rp
from common import (AUTOSOME, CACHE, EXT, MARKS, OUT, RUN, Cover, chrom_sizes, conditional_test, dump, excess_per_1000,
                    linked_components, load_chain, map_points, matched_frame, read_peaks, stratum_table)

SEED, BIN, HALF, DRAWS = 20261216, 50, 5, 10000
CAL = dict(dist=5000, gc=0.05, map=0.05)
OFFSETS = np.array([s * d for d in range(10000, 25001, 1000) for s in (1, -1)])


class Binned:
    """Per-chromosome 50-bp bin means with window means by cumulative sums."""

    def __init__(self):
        self.cum = {}

    def add(self, chrom, per_bin):
        self.cum[chrom] = np.r_[0.0, np.cumsum(per_bin, dtype=np.float64)]

    def window(self, chrom, pos):
        c = self.cum[chrom]
        b = np.asarray(pos, np.int64) // BIN
        lo, hi = np.clip(b - HALF, 0, len(c) - 1), np.clip(b + HALF, 0, len(c) - 1)
        return np.where(hi > lo, (c[hi] - c[lo]) / np.maximum(hi - lo, 1), np.nan)

    def total(self, chrom, a, b):
        """Sum of bin means x 50 over [a, b): the number of flagged bases, to bin resolution."""
        c = self.cum[chrom]
        return (c[np.clip(b // BIN, 0, len(c) - 1)] - c[np.clip(a // BIN, 0, len(c) - 1)]) * BIN


def sequence_tracks(sp, sizes):
    tb = py2bit.open(str(EXT / ("hg38.2bit" if sp == "h" else "mm10.2bit")))
    gc, nn = Binned(), Binned()
    for c, n in sizes.items():
        s = np.frombuffer(tb.sequence(c).encode("ascii"), np.uint8) | 32      # lower-case codes
        m = (n // BIN) * BIN
        gc.add(c, ((s[:m] == 103) | (s[:m] == 99)).reshape(-1, BIN).mean(1))
        nn.add(c, (s[:m] == 110).reshape(-1, BIN).mean(1))
    tb.close()
    return gc, nn


def mappability_track(sp, sizes):
    """Returns a function (chrom, positions in hg38 or mm10) -> window mappability, NaN where unavailable."""
    path = EXT / ("hg38.k50.Umap.MultiTrackMappability.bw" if sp == "h" else "mm9.CrgMapabilityAlign50mer.bigWig")
    bw = pyBigWig.open(str(path))
    M = Binned()
    for c, n in bw.chroms().items():
        if c not in sizes:
            continue
        v = np.nan_to_num(bw.values(c, 0, n, numpy=True))
        M.add(c, v[:(n // BIN) * BIN].reshape(-1, BIN).mean(1))
    bw.close()
    if sp == "h":
        return lambda chrom, pos: M.window(chrom, pos)
    blocks, names = load_chain(CACHE / "chain9", set(sizes))

    def lifted(chrom, pos):
        n, cid, qn, st, q, fwd = map_points(blocks.get(chrom), pos)
        out = np.full(len(pos), np.nan)
        for k in np.unique(qn[qn >= 0]):
            if names[k] in M.cum:
                i = qn == k
                out[i] = M.window(names[k], fwd[i])
        return out

    return lifted


def read3(lines):
    """First three columns (chrom, start, end) of the autosomal data lines of a peak file."""
    rows = []
    for ln in lines:
        v = (ln.decode() if isinstance(ln, bytes) else ln).split()
        if len(v) >= 3 and AUTOSOME.match(v[0]) and v[1].isdigit() and v[2].isdigit():
            rows.append((v[0], int(v[1]), int(v[2])))
    return pd.DataFrame(rows, columns=["c", "s", "e"])


def std_diff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    s = np.sqrt((np.nanvar(a, ddof=1) + np.nanvar(b, ddof=1)) / 2)
    return float((np.nanmean(a) - np.nanmean(b)) / s) if s > 0 else 0.0


def marks_at(cov, chrom, pos):
    ac, m1, m3 = (cov[m][chrom].contains(pos) for m in MARKS)
    return (ac & m1 & ~m3).astype(int)


# ----------------------------------------------------------------------------- one species at a time
def species(sp):
    sizes = chrom_sizes(sp)
    ann = rp.annotate(sp)
    coding, promoters = rp.gene_model(rp._cache["gtf", sp], sizes)
    assign = rp.make_assigner(coding, promoters)
    rep = rp._cache["rep", sp]
    empty = np.zeros((0, 2), np.int64)
    peaks = {m: read_peaks(CACHE / f"{sp}{m}", sizes) for m in MARKS}
    cov = {m: {c: Cover(peaks[m].get(c, empty)) for c in sizes} for m in MARKS}
    bl = pd.read_csv(EXT / ("hg38-blacklist.v2.bed.gz" if sp == "h" else "mm10-blacklist.v2.bed.gz"), sep="\t",
                     header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    black = {c: Cover(bl.loc[bl.c == c, ["s", "e"]].to_numpy()) for c in sizes}
    gc, nn = sequence_tracks(sp, sizes)
    mapp = mappability_track(sp, sizes)

    erv = ann["erv"][ann["erv"].dist < 50000].copy()
    near = pd.read_csv(RUN / f"{sp}_matches.tsv", sep="\t").rename(columns={"erv_start": "start", "erv_end": "end"})
    E = erv.merge(near[["chrom", "start", "end", "control", "control_active", "erv_active"]],
                  on=["chrom", "start", "end"])
    assert len(E) == len(near) and (E.active == E.erv_active).all()
    E = E.sort_values(["gene", "chrom", "start"]).reset_index(drop=True)
    flow = dict(with_near_control=len(E))
    parts = []
    for c, x in E.groupby("chrom"):
        mid, ctl = x.mid.to_numpy(), x.control.to_numpy()
        x = x.assign(gc=gc.window(c, mid), nfrac=nn.window(c, mid), map=mapp(c, mid),
                     black=black[c].contains(mid),
                     near_gc=gc.window(c, ctl), near_map=mapp(c, ctl), near_dist=assign(c, ctl)[1])
        # candidate positions 10-25 kb away, both sides, 1 kb steps
        pos = (mid[:, None] + OFFSETS[None, :]).ravel()
        row = np.repeat(np.arange(len(x)), len(OFFSETS))
        ok = (pos >= 0) & (pos < sizes[c])
        pos_c = np.clip(pos, 0, sizes[c] - 1)
        g, d, a_ok = assign(c, pos_c)
        ok &= a_ok & (g == x.gene.to_numpy()[row]) & (d < 50000) & ~rep[c].contains(pos_c)
        ok &= ~black[c].contains(pos_c) & (nn.window(c, pos_c) == 0)
        cand = pd.DataFrame(dict(row=row[ok], pos=pos_c[ok], dist=d[ok]))
        cand["gc"], cand["map"] = gc.window(c, cand.pos.to_numpy()), mapp(c, cand.pos.to_numpy())
        ref = x.iloc[cand.row.to_numpy()]
        dd = np.abs(cand.dist.to_numpy() - ref.dist.to_numpy())
        dg = np.abs(cand.gc.to_numpy() - ref.gc.to_numpy())
        dm = np.abs(cand["map"].to_numpy() - ref["map"].to_numpy())
        cand["c1"] = dd <= CAL["dist"]
        cand["c2"] = cand.c1 & (dg <= CAL["gc"])
        cand["c3"] = cand.c2 & (dm <= CAL["map"])                   # NaN mappability fails the caliper
        cand["cost"] = dd / CAL["dist"] + dg / CAL["gc"] + dm / CAL["map"]
        has = lambda col: np.bincount(cand.row[cand[col]] if col else cand.row, minlength=len(x)) > 0
        x = x.assign(s0=has(None), s1=has("c1"), s2=has("c2"), s3=has("c3"))
        # nearest-cost match without replacement, in fixed gene/coordinate order; ties to the lower coordinate
        used = set(ctl.tolist())
        far = np.full(len(x), -1, np.int64)
        fgc, fmap, fdist = (np.full(len(x), np.nan) for _ in range(3))
        cc = cand[cand.c3].sort_values(["row", "cost", "pos"])
        for r, grp in cc.groupby("row", sort=True):
            for p, a, b, dist in zip(grp.pos, grp.gc, grp["map"], grp.dist):
                if p not in used:
                    used.add(p)
                    far[r], fgc[r], fmap[r], fdist[r] = p, a, b, dist
                    break
        x = x.assign(far=far, far_gc=fgc, far_map=fmap, far_dist=fdist)
        x["far_active"] = np.where(far >= 0, marks_at(cov, c, np.maximum(far, 0)), -1)
        parts.append(x)
    E = pd.concat(parts, ignore_index=True)
    flow.update(candidate_nonrepeat_same_gene_callable=int(E.s0.sum()), within_tss_caliper=int(E.s1.sum()),
                within_gc_caliper=int(E.s2.sum()), within_mappability_caliper=int(E.s3.sum()),
                matched_without_replacement=int((E.far >= 0).sum()),
                erv_mappability_missing=int(E["map"].isna().sum()))
    Fm = E[E.far >= 0]
    bal = []
    for label, t, cols in (("ERV vs near control (2-5 kb), all matched", E, ("near_gc", "near_map", "near_dist")),
                           ("ERV vs near control, far-matched subset", Fm, ("near_gc", "near_map", "near_dist")),
                           ("ERV vs far control (10-25 kb), calipers", Fm, ("far_gc", "far_map", "far_dist"))):
        for name, a, b in (("GC fraction", "gc", cols[0]), ("mappability", "map", cols[1]),
                           ("distance to TSS", "dist", cols[2])):
            bal.append(dict(species=sp, comparison=label, covariate=name, n=len(t), mean_erv=float(np.nanmean(t[a])),
                            mean_control=float(np.nanmean(t[b])), std_diff=std_diff(t[a], t[b])))

    # ---- annulus background (4.6.2): nonrepeat acetylation points 50-100 kb from the TSS
    def points(discovery=True):
        out = {}
        if discovery:
            for c in sizes:
                iv = peaks["H3K27ac"].get(c, empty)
                mid = (iv[:, 0] + iv[:, 1] - 1) // 2
                k = ~rep[c].contains(mid) & cov["H3K4me1"][c].contains(mid) & ~cov["H3K4me3"][c].contains(mid)
                out[c] = iv[k][np.argsort(mid[k])], np.sort(mid[k])
            return out
        if sp == "h":
            with gzip.open(CACHE / "h_external", "rt") as f:
                t = read3(f)
        else:                                             # mm9 broad peaks, lifted to mm10 as whole intervals
            with tarfile.open(CACHE / "m_external") as tf:
                with gzip.GzipFile(fileobj=tf.extractfile("GSM1035380_ts_h3k27ac_broad_peaks.bed.gz")) as f:
                    t = read3(f)
            t = t[t.c.isin(sizes)]
            blocks, names = load_chain(EXT / "mm9ToMm10.over.chain.gz", set(sizes))
            lifted = []
            for c, x in t.groupby("c"):
                a = map_points(blocks.get(c), x.s.to_numpy())
                b = map_points(blocks.get(c), x.e.to_numpy() - 1)
                k = (a[2] >= 0) & (a[2] == b[2]) & (a[3] == 1) & (b[3] == 1) & (b[5] > a[5])
                lifted.append(pd.DataFrame(dict(c=[names[j] for j in a[2][k]], s=a[5][k], e=b[5][k] + 1)))
            t = pd.concat(lifted)
        t = t[t.c.isin(sizes)]
        for c, x in t.groupby("c"):
            iv = x[["s", "e"]].to_numpy(np.int64)
            mid = (iv[:, 0] + iv[:, 1] - 1) // 2
            k = ~rep[c].contains(mid)
            out[c] = iv[k][np.argsort(mid[k])], np.sort(mid[k])
        return out

    def annulus(pts, chrom, tss):
        iv, mid = pts.get(chrom, (empty, np.zeros(0, np.int64)))
        n, call = 0, 0.0
        for a, b in ((tss - 100000, tss - 50000), (tss + 50001, tss + 100001)):
            if a < 0 or b > sizes[chrom]:
                return np.nan, np.nan                     # truncated annulus: missing, not zero
            i, j = np.searchsorted(mid, a), np.searchsorted(mid, b)
            n += int(((iv[i:j, 0] >= a) & (iv[i:j, 1] <= b)).sum())   # peak wholly outside the focal window
            call += (b - a) - rep[chrom].covered(a, b) - nn.total(chrom, a, b) - black[chrom].covered(a, b)
        return (n, call) if call >= 10000 else (np.nan, np.nan)

    P = pd.read_csv(RUN / "opportunities.tsv", sep="\t", dtype={"stratum": str})
    gene = P[[sp, sp + "chr", sp + "tss"]].rename(columns={sp: "gene", sp + "chr": "chrom", sp + "tss": "tss"})
    for tag, pts in (("ann", points(True)), ("ext", points(False))):
        r = np.array([annulus(pts, c, t) for c, t in zip(gene.chrom, gene.tss)], float)
        gene[tag + "_n"], gene[tag + "_callable"] = r[:, 0], r[:, 1]
    # ---- gene-level covariates for the cross-fitted model
    w = erv.assign(len=erv.end - erv.start)
    agg = w.groupby("gene").agg(erv_bases=("len", "sum"), mean_div=("div", "mean"))
    eg = E.groupby("gene").agg(mean_gc=("gc", "mean"), mean_map=("map", "mean"))
    dens = {}
    for c, x in coding.groupby("chrom"):
        t = np.sort(x.tss.to_numpy())
        dens.update(zip(x.gene, np.searchsorted(t, x.tss + 500000) - np.searchsorted(t, x.tss - 500000)))
    gene = gene.join(agg, on="gene").join(eg, on="gene")
    gene["gene_density"] = gene.gene.map(dens)
    return dict(E=E, flow=flow, balance=bal, gene=gene)


# ------------------------------------------------------------------------------------- cohort analyses
def paired_boot(df, cols, code, comp, draws=DRAWS):
    """Excess per 1,000 for each (human, mouse) column pair, with shared component resamples."""
    rng = np.random.default_rng(SEED)
    x = [(df[a].to_numpy(float), df[b].to_numpy(float)) for a, b in cols]
    one = np.ones(len(df))
    est = np.array([excess_per_1000(code, one, a, b) for a, b in x])
    nc = comp.max() + 1
    out = np.empty((draws, len(x)))
    for i in range(draws):
        wt = np.bincount(rng.integers(nc, size=nc), minlength=nc)[comp].astype(float)
        out[i] = [excess_per_1000(code, wt, a, b) for a, b in x]
    return est, out


def ci(v):
    return [float(q) for q in np.quantile(v, [0.025, 0.975])]


def ridge_logit(X, y, lam):
    Xb = np.c_[np.ones(len(X)), X]
    b = np.zeros(Xb.shape[1])
    pen = lam * np.eye(Xb.shape[1])
    pen[0, 0] = 0
    for _ in range(60):
        p = expit(Xb @ b)
        step = np.linalg.solve((Xb * (p * (1 - p) + 1e-9)[:, None]).T @ Xb + pen, Xb.T @ (y - p) - pen @ b)
        b += step
        if np.abs(step).max() < 1e-8:
            break
    return b


def crossfit(X, y, fold):
    """Held-out probabilities; standardisation and penalty chosen inside the training folds only."""
    p = np.empty(len(y))
    for k in range(5):
        tr, te = fold != k, fold == k
        mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-9
        Z = (X - mu) / sd
        inner = fold[tr] % 3 if k % 3 else (fold[tr] + 1) % 3      # three groups of training folds
        best, lam_best = np.inf, 1.0
        for lam in (0.01, 0.1, 1.0, 10.0, 100.0):
            dev = 0.0
            for j in np.unique(inner):
                b = ridge_logit(Z[tr][inner != j], y[tr][inner != j], lam)
                q = np.clip(expit(np.c_[np.ones((inner == j).sum()), Z[tr][inner == j]] @ b), 1e-9, 1 - 1e-9)
                yy = y[tr][inner == j]
                dev -= (yy * np.log(q) + (1 - yy) * np.log(1 - q)).sum()
            if dev < best:
                best, lam_best = dev, lam
        b = ridge_logit(Z[tr], y[tr], lam_best)
        p[te] = expit(np.c_[np.ones(te.sum()), Z[te]] @ b)
    return p


def main():
    S = {sp: species(sp) for sp in "hm"}
    res = dict(calipers=CAL, flow={sp: S[sp]["flow"] for sp in "hm"})
    pd.DataFrame(S["h"]["balance"] + S["m"]["balance"]).to_csv(OUT / "covariate_balance.tsv", sep="\t", index=False)
    for sp in "hm":
        S[sp]["E"][["gene", "chrom", "start", "end", "name", "fam", "div", "dist", "active", "gc", "map", "control",
                    "control_active", "near_gc", "near_map", "near_dist", "far", "far_active", "far_gc", "far_map",
                    "far_dist"]].to_csv(OUT / f"position_covariates_{sp}.tsv.gz", sep="\t", index=False)

    # ---- 4.6.1 near and far controls on their common support
    M = matched_frame()
    F = M.copy()
    for sp in "hm":
        t = S[sp]["E"][S[sp]["E"].far >= 0]
        a = t.groupby("gene").agg(fe=("active", "max"), fn=("control_active", "max"), ff=("far_active", "max"),
                                  fk=("far", "size"))
        F = F.merge(a.add_prefix(sp + "_"), left_on=sp, right_index=True)
        F[sp + "amount"] = np.select([F[sp + "_fk"] == 1, F[sp + "_fk"] <= 4], [0, 1], 2)
    F["stratum"] = F[[s + t for s in "hm" for t in ("amount", "other", "exp")]].astype(str).agg("".join, axis=1)
    F = F.reset_index(drop=True)
    code, comp = pd.factorize(F.stratum)[0], linked_components(F)
    est, bs = paired_boot(F, [("h_fe", "m_fe"), ("h_fn", "m_fn"), ("h_ff", "m_ff")], code, comp)
    lab = ["ERV", "near control", "far control"]
    far = dict(gene_pairs=len(F), components=int(comp.max() + 1),
               joint={k: int((F[a] * F[b]).sum()) for k, (a, b) in zip(lab, [("h_fe", "m_fe"), ("h_fn", "m_fn"),
                                                                           ("h_ff", "m_ff")])},
               positives={k: [int(F[a].sum()), int(F[b].sum())] for k, (a, b) in zip(
                   lab, [("h_fe", "m_fe"), ("h_fn", "m_fn"), ("h_ff", "m_ff")])})
    for i, k in enumerate(lab):
        far[k] = dict(per_1000=float(est[i]), interval=ci(bs[:, i]))
    for name, i, j in (("ERV minus near control", 0, 1), ("ERV minus far control", 0, 2),
                       ("near minus far control", 1, 2)):
        far[name] = dict(per_1000=float(est[i] - est[j]), interval=ci(bs[:, i] - bs[:, j]))
    worst = pd.DataFrame(S["h"]["balance"] + S["m"]["balance"])
    worst = worst[worst.comparison.str.contains("far control")]
    far["max_abs_std_diff_far"] = float(worst.std_diff.abs().max())
    far["balance_passes"] = bool(far["max_abs_std_diff_far"] <= 0.1)
    res["far_control"] = far
    F[["h", "m", "symbol", "h_fe", "m_fe", "h_fn", "m_fn", "h_ff", "m_ff", "stratum"]].to_csv(
        OUT / "far_control_cohort.tsv", sep="\t", index=False)

    # ---- 4.6.2 annulus background on the identical callable subset
    P = pd.read_csv(RUN / "opportunities.tsv", sep="\t", dtype={"stratum": str})
    for sp in "hm":
        g = S[sp]["gene"].set_index("gene")
        for col in ("ann_n", "ann_callable", "ext_n", "ext_callable", "erv_bases", "mean_div", "mean_gc", "mean_map",
                    "gene_density"):
            P[sp + "_" + col] = P[sp].map(g[col])
    ok = P[[s + "_" + c for s in "hm" for c in ("ann_n", "ext_n")]].notna().all(1)
    res["annulus"] = dict(cohort=len(P), callable_both_assays=int(ok.sum()))
    Q = P[ok].reset_index(drop=True)
    s = Q.stratum.str
    spec = {"original strata": s[0] + s[1] + s[2] + s[3] + s[4] + s[5],
            "omit local activity": s[0] + s[2] + s[3] + s[5], "opportunity bins alone": s[0] + s[3],
            "annulus activity, discovery assay": s[0] + (Q.h_ann_n > 0).astype(int).astype(str) + s[2] + s[3]
            + (Q.m_ann_n > 0).astype(int).astype(str) + s[5],
            "annulus activity, additional ChIP": s[0] + (Q.h_ext_n > 0).astype(int).astype(str) + s[2] + s[3]
            + (Q.m_ext_n > 0).astype(int).astype(str) + s[5]}
    Mq = M.merge(Q[["h", "m"]], on=["h", "m"]).reset_index(drop=True)
    qs = Q.set_index(["h", "m"])
    comp_q = {r: linked_components(Q, r) for r in (100000, 200000)}
    comp_m = linked_components(Mq)
    rows = []
    for name, strat in spec.items():
        t = conditional_test(stratum_table(Q.assign(stratum=strat)))
        c = pd.factorize(strat)[0]
        row = dict(model=name, pairs=len(Q), both=t["both"], expected=t["expected"], OR=t["OR"], lo95=t["lo95"],
                   hi95=t["hi95"], p_two=t["p_two"])
        for r, cp in comp_q.items():
            e, b = paired_boot(Q, [("hpos", "mpos")], c, cp, 2000)
            row[f"excess_per_1000_reach{r // 1000}kb"] = float(e[0])
            row[f"interval_reach{r // 1000}kb"] = ci(b[:, 0])
        # the same adjustment for the matched arms (matched fragment counts for the opportunity bins)
        sm = Mq.stratum.str
        key = pd.MultiIndex.from_frame(Mq[["h", "m"]])
        act = {"annulus activity, discovery assay": ("h_ann_n", "m_ann_n"),
               "annulus activity, additional ChIP": ("h_ext_n", "m_ext_n")}
        if name in act:
            ah, am = ((qs.loc[key, k].to_numpy() > 0).astype(int).astype(str) for k in act[name])
            ms = sm[0] + ah + sm[2] + sm[3] + am + sm[5]
        else:
            ms = {"original strata": Mq.stratum, "omit local activity": sm[0] + sm[2] + sm[3] + sm[5],
                  "opportunity bins alone": sm[0] + sm[3]}[name]
        e, b = paired_boot(Mq, [("h_e", "m_e"), ("h_c", "m_c")], pd.factorize(ms)[0], comp_m, 2000)
        row.update(matched_pairs=len(Mq), ERV=float(e[0]), control=float(e[1]), direct=float(e[0] - e[1]),
                   direct_interval=ci(b[:, 0] - b[:, 1]))
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT / "annulus_models.tsv", sep="\t", index=False)
    near_other = []
    for sp in "hm":
        for _, x in P.groupby(sp + "chr"):
            t = np.sort(x[sp + "tss"].to_numpy())
            d = np.minimum(np.diff(t, prepend=-10 ** 12), np.diff(t, append=10 ** 12))
            near_other.append((d < 150000).sum())
    res["annulus"]["share_of_gene_annuli_overlapping_another_cohort_window"] = float(sum(near_other) / (2 * len(P)))

    # ---- 5B cross-fitted penalised logistic model (callable subset, no missing covariates)
    R = Q.dropna(subset=[s + "_" + c for s in "hm" for c in ("mean_gc", "mean_map")]).reset_index(drop=True)
    comp = linked_components(R)
    rep_gene = R.groupby(comp).h.min()                    # deterministic fold of each whole component
    fold = np.array([int(hashlib.sha256(g.encode()).hexdigest(), 16) % 5 for g in rep_gene])[comp]

    def design(sp, n):
        return np.c_[np.log(n), np.log1p(R[sp + "bg"]), np.clip(R[sp + "expr"], -8, 12),
                     np.log1p(R[sp + "_ann_n"] / R[sp + "_ann_callable"] * 1e5), np.log(R[sp + "_erv_bases"]),
                     R[sp + "_mean_div"], R[sp + "_mean_gc"], R[sp + "_mean_map"], np.log(R[sp + "_gene_density"])]

    names = ["log fragments", "log(1 + nonrepeat points)", "expression", "log(1 + annulus density)",
             "log ERV bases", "mean divergence", "mean GC", "mean mappability", "log gene density"]
    fit = {}
    for sp in "hm":
        y = R[sp + "pos"].to_numpy(float)
        fit[sp] = y - crossfit(design(sp, R[sp + "n"]), y, fold)
    cen = lambda r: r - np.array([r[fold == k].mean() for k in range(5)])[fold]
    prod = cen(fit["h"]) * cen(fit["m"])
    rng = np.random.default_rng(SEED)
    nc = comp.max() + 1
    bs = [(np.bincount(rng.integers(nc, size=nc), minlength=nc)[comp] * prod).sum() / len(R) * 1000
          for _ in range(DRAWS)]
    strat = conditional_test(stratum_table(R))
    cal = []
    for sp in "hm":
        ph = R[sp + "pos"] - fit[sp]
        for key, lab in ((np.select([R[sp + "n"] == 1, R[sp + "n"] <= 4], ["1", "2-4"], "5+"), "opportunity"),
                         (R[sp + "chr"], "chromosome")):
            g = pd.DataFrame(dict(k=key, y=R[sp + "pos"], p=ph)).groupby("k").agg(n=("y", "size"), y=("y", "mean"),
                                                                                    p=("p", "mean"))
            cal.append(dict(species=sp, by=lab, max_abs_gap=float((g.y - g.p).abs().max()), groups=len(g)))
    res["crossfit"] = dict(pairs=len(R), covariates=names, folds=np.bincount(fold).tolist(),
                           residual_product_per_1000=float(prod.mean() * 1000), interval=ci(bs),
                           stratified_excess_same_pairs=float(1000 * (strat["both"] - strat["expected"]) / len(R)),
                           calibration=cal)
    dump(OUT / "covariates.json", res)
    import json
    print(json.dumps(res, indent=1)[:6000])
    print(pd.DataFrame(S["h"]["balance"] + S["m"]["balance"]).round(3).to_string())
    print(pd.DataFrame(rows).round(3).to_string())


if __name__ == "__main__":
    main()
