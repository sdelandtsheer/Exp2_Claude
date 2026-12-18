"""Shared routines of the agent analyses (work order sections 4.5, 4.6 and 5).

Everything here is an independent NumPy/pandas implementation. It does not import the core program, so
agreement between the two is evidence that neither contains a private error.

Coordinate conventions: BED, rmsk and chain coordinates are zero-based and half-open; GTF is one-based and
closed and is converted on reading. A transcription start site (TSS) is one zero-based base.
"""
from pathlib import Path
import gzip
import json
import re

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "cache"
EXT = ROOT / "cache_ext"
RUN = ROOT / "runs" / "20261218T105819740430Z"          # the completed core run analysed here
OUT = ROOT / "final" / "tables"
MARKS = ("H3K27ac", "H3K4me1", "H3K4me3")
ERV_FAMILIES = ("ERV1", "ERVK", "ERVL")
AUTOSOME = re.compile(r"chr[1-9][0-9]?$")


# ----------------------------------------------------------------------------------------------- inputs
def chrom_sizes(sp):
    """Autosome sizes of hg38 (sp='h') or mm10 (sp='m')."""
    t = pd.read_csv(CACHE / f"{sp}sizes", sep="\t", header=None, usecols=[0, 1], names=["c", "n"])
    t = t[t.c.str.match(AUTOSOME)]
    assert len(t) == (22 if sp == "h" else 19)
    return dict(zip(t.c, t.n))


def read_gtf(sp):
    """Gene and transcript records of the GENCODE file: chrom, feature, zero-based start, end, strand, ids."""
    rows = []
    with gzip.open(CACHE / f"{sp}gtf", "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            v = line.rstrip("\n").split("\t")
            if v[2] not in ("gene", "transcript"):
                continue
            a = v[8]
            rows.append((v[0], v[2], int(v[3]) - 1, int(v[4]), v[6],
                         re.search(r'gene_id "([^".]+)', a).group(1),
                         'gene_type "protein_coding"' in a,
                         'transcript_type "protein_coding"' in a))
    return pd.DataFrame(rows, columns=["chrom", "feature", "start", "end", "strand", "gene", "coding_gene",
                                       "coding_tx"])


def read_peaks(path, sizes):
    """Peak intervals per autosome as a sorted, de-duplicated (start, end) array (gzip-compressed BED)."""
    t = pd.read_csv(path, sep=r"\s+", header=None, comment="#", usecols=[0, 1, 2], names=["c", "s", "e"],
                    dtype={"c": str}, compression="gzip")
    t = t[t.c.isin(sizes)].drop_duplicates().sort_values(["c", "s", "e"])
    return {c: g[["s", "e"]].to_numpy(np.int64) for c, g in t.groupby("c")}


def read_rmsk(sp, sizes):
    """RepeatMasker rows on autosomes: milliDiv, chrom, start, end, strand, repName, repClass, repFamily."""
    t = pd.read_csv(CACHE / f"{sp}rmsk", sep="\t", header=None, usecols=[2, 5, 6, 7, 9, 10, 11, 12],
                    names=["div", "chrom", "start", "end", "strand", "name", "cls", "fam"], encoding="latin1", compression="gzip",
                    dtype={"chrom": "category", "strand": "category", "name": "category", "cls": "category",
                           "fam": "category"})
    t = t[t.chrom.isin(list(sizes))].copy()
    t["chrom"] = t.chrom.astype(str)
    return t


# -------------------------------------------------------------------------------------------- intervals
class Cover:
    """Point containment and covered-base counts for a set of half-open intervals on one chromosome."""

    def __init__(self, iv):
        iv = np.asarray(iv, np.int64).reshape(-1, 2)
        iv = iv[np.lexsort((iv[:, 1], iv[:, 0]))]
        self.s = iv[:, 0]
        self.pmax = np.maximum.accumulate(iv[:, 1]) if len(iv) else iv[:, 1]
        # merged union, for covered-base counts
        if len(iv):
            new = np.r_[True, iv[1:, 0] > self.pmax[:-1]]
            self.ms = iv[new, 0]
            self.me = np.maximum.reduceat(iv[:, 1], np.flatnonzero(new))
        else:
            self.ms = self.me = np.zeros(0, np.int64)
        self.cum = np.r_[0, np.cumsum(self.me - self.ms)]

    def contains(self, x):
        x = np.asarray(x, np.int64)
        i = np.searchsorted(self.s, x, "right") - 1
        return (i >= 0) & (x < self.pmax[np.maximum(i, 0)]) if len(self.s) else np.zeros(x.shape, bool)

    def _upto(self, x):
        i = np.searchsorted(self.ms, x, "right") - 1
        j = np.maximum(i, 0)
        part = np.clip(x - self.ms[j], 0, self.me[j] - self.ms[j]) if len(self.ms) else 0
        return np.where(i >= 0, self.cum[j] + part, 0)

    def covered(self, a, b):
        """Number of bases of [a, b) covered by the union of the intervals."""
        a, b = np.asarray(a, np.int64), np.asarray(b, np.int64)
        return self._upto(b) - self._upto(a) if len(self.ms) else np.zeros(a.shape, np.int64)


# ------------------------------------------------------------------------- conditional (exact) screen model
def stratum_table(df, h="hpos", m="mpos", stratum="stratum"):
    """Per stratum: N pairs, human positives, mouse positives, jointly positive."""
    g = df.assign(_o=df[h] * df[m]).groupby(stratum, sort=True)
    return pd.DataFrame({"N": g.size(), "H": g[h].sum(), "M": g[m].sum(), "both": g["_o"].sum()}).astype(int)


def conditional_test(tab):
    """Stratified conditional test with both margins fixed in every stratum.

    The joint count in a stratum is hypergeometric under exchangeability; the total is their convolution.
    Returns counts, expectation, tails, the conditional maximum-likelihood common odds ratio, the 95% interval
    obtained by inverting equal-tailed tests, and the power at odds ratio 2 of the two-sided 5% test's upper
    region. Boundary estimates are returned as 0.0 or None (unbounded / unidentified), never imputed.
    """
    N, H, M, K = (tab[c].to_numpy() for c in ("N", "H", "M", "both"))
    lo = np.maximum(0, H + M - N)
    p = np.array([1.0])
    for n, a, b, l in zip(N, H, M, lo):
        p = np.convolve(p, hypergeom.pmf(np.arange(l, min(a, b) + 1), n, a, b))
    p = p / p.sum()
    z = int(K.sum() - lo.sum())
    out = dict(N=int(N.sum()), H=int(H.sum()), M=int(M.sum()), both=int(K.sum()),
               expected=float((H * M / N).sum()), strata=len(N),
               p_enrich=float(min(1, p[z:].sum())), p_deplete=float(min(1, p[:z + 1].sum())))
    out["p_two"] = float(min(1, 2 * min(out["p_enrich"], out["p_deplete"])))
    out.update(OR=None, lo95=None, hi95=None, power_OR2=None)
    if len(p) < 2 or p[z] == 0:
        return out
    k = np.arange(len(p))
    logp = np.where(p > 0, np.log(np.maximum(p, 1e-300)), -np.inf)

    def tilted(theta):
        w = logp + k * theta
        w = np.exp(w - w.max())
        return w / w.sum()

    def solve(fun):
        if fun(-16.0) >= 0:
            return 0.0
        if fun(16.0) <= 0:
            return None
        return float(np.exp(brentq(fun, -16.0, 16.0, xtol=1e-13, rtol=1e-13)))

    out["OR"] = solve(lambda t: (k * tilted(t)).sum() - z)
    out["lo95"] = solve(lambda t: tilted(t)[z:].sum() - 0.025)
    out["hi95"] = solve(lambda t: 0.025 - tilted(t)[:z + 1].sum())
    upper = np.cumsum(p[::-1])[::-1]                      # P(K >= j) under the null
    crit = np.flatnonzero(upper <= 0.025)
    out["power_OR2"] = float(tilted(np.log(2.0))[crit[0]:].sum()) if len(crit) else 0.0
    return out


# ----------------------------------------------------------------- residual excess and linked components
def excess_per_1000(code, w, u, v):
    """1,000 x (weighted joint positives - sum over strata of expected joint positives) / weighted pairs."""
    den = np.bincount(code, w)
    a, b = np.bincount(code, w * u), np.bincount(code, w * v)
    return 1000 * ((w * u * v).sum() - (a * b / np.maximum(den, 1.0)).sum()) / w.sum()


def linked_components(df, reach=100000):
    """Transitive closure of gene pairs whose TSSs lie within `reach` on either assembly (overlapping 50 kb
    windows for the default). Returns one integer label per row."""
    parent = np.arange(len(df))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    df = df.reset_index(drop=True)
    for sp in "hm":
        for _, r in df.groupby(sp + "chr"):
            t = r[sp + "tss"].sort_values()
            i = t.index.to_numpy()
            for j in np.flatnonzero(np.diff(t.to_numpy()) < reach):
                parent[root(i[j])] = root(i[j + 1])
    return np.unique([root(i) for i in range(len(df))], return_inverse=True)[1]


def matched_frame():
    """The matched cohort of the core run: one row per gene pair with gene-level ERV (e) and control (c)
    indicators, and strata rebuilt from the matched fragment counts (as in the work order's audit)."""
    df = pd.read_csv(RUN / "opportunities.tsv", sep="\t", dtype={"stratum": str})
    keys = []
    for sp in "hm":
        s = pd.read_csv(RUN / f"{sp}_matches.tsv", sep="\t")
        a = s.groupby("gene").agg(e=("erv_active", "max"), c=("control_active", "max"), n=("control", "size"))
        df = df.merge(a.add_prefix(sp + "_"), left_on=sp, right_index=True, validate="one_to_one")
        df[sp + "amount"] = np.select([df[sp + "_n"] == 1, df[sp + "_n"] <= 4], [0, 1], 2)
        df[sp + "other"] = (df[sp + "bg"] > 0).astype(int)
        df[sp + "exp"] = (df[sp + "expr"] > -1).astype(int)
        keys += [sp + t for t in ("amount", "other", "exp")]
    df["stratum"] = df[keys].astype(str).agg("".join, axis=1)
    return df.reset_index(drop=True)


def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, allow_nan=False) + "\n")
    tmp.replace(path)


# ------------------------------------------------------------------------------------- chain alignments
def load_chain(path, tchroms):
    """Aligned blocks of a UCSC chain file on the wanted target chromosomes.

    Returns {chrom: dict(ts, te, q0, strand, qn, cid, qsize, es)} sorted by target start, plus the list of
    query names. q0 is the query coordinate of the block start on the chain's query strand; a forward
    coordinate is q for '+' chains and qsize - 1 - q for '-' chains.
    """
    from array import array
    store, qnames, qidx = {}, [], {}
    cur = None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "c":
                v = line.split()
                assert v[4] == "+", "unexpected target strand"
                c = v[2]
                if c not in tchroms:
                    cur = None
                    continue
                cur = store.setdefault(c, [array("i") for _ in range(7)])
                x, y, cid = int(v[5]), int(v[10]), int(v[12])
                st = 1 if v[9] == "+" else -1
                qs = int(v[8])
                qn = qidx.setdefault(v[7], len(qnames))
                if qn == len(qnames):
                    qnames.append(v[7])
            elif cur is not None and line != "\n":
                v = line.split()
                n = int(v[0])
                cur[0].append(x); cur[1].append(x + n); cur[2].append(y); cur[3].append(st)
                cur[4].append(qn); cur[5].append(cid); cur[6].append(qs)
                if len(v) == 3:
                    x += n + int(v[1]); y += n + int(v[2])
    out = {}
    for c, a in store.items():
        a = [np.frombuffer(z, dtype=np.int32) for z in a]
        o = np.argsort(a[0], kind="stable")
        d = dict(zip(("ts", "te", "q0", "strand", "qn", "cid", "qsize"), (z[o] for z in a)))
        d["es"] = np.sort(d["te"])
        out[c] = d
    return out, qnames


def map_points(blocks, x):
    """Map target positions through the blocks of one chromosome.

    Returns n (number of blocks containing each point), and for points contained in exactly one block the
    chain id, query-name code, strand, chain-strand query coordinate and forward query coordinate (else -1).
    """
    x = np.asarray(x, np.int64)
    neg = np.full(len(x), -1, np.int64)
    if blocks is None or len(x) == 0:
        return np.zeros(len(x), np.int64), neg, neg.copy(), neg.copy(), neg.copy(), neg.copy()
    ts, te = blocks["ts"], blocks["te"]
    i = np.searchsorted(ts, x, "right") - 1
    n = (i + 1) - np.searchsorted(blocks["es"], x, "right")
    j = np.maximum(i, 0)
    hit = (i >= 0) & (te[j] > x)
    for k in np.flatnonzero((n == 1) & ~hit):             # the single containing block starts earlier (rare)
        b = i[k]
        while b >= 0 and te[b] <= x[k]:
            b -= 1
        j[k], hit[k] = max(b, 0), b >= 0
    ok = (n == 1) & hit
    q = blocks["q0"][j].astype(np.int64) + (x - ts[j])
    st = blocks["strand"][j].astype(np.int64)
    fwd = np.where(st > 0, q, blocks["qsize"][j].astype(np.int64) - 1 - q)
    pick = lambda a: np.where(ok, a, -1)
    return n, pick(blocks["cid"][j].astype(np.int64)), pick(blocks["qn"][j].astype(np.int64)), \
        np.where(ok, st, 0), pick(q), pick(fwd)
