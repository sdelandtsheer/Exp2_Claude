"""Work order 5C. Ancestry states of every eligible ERV fragment from pairwise chain alignments, blind to marks.

For each fragment within 50 kb of its gene and each comparison genome, thirty flank probes (every 10 bp over
150 bp on each side) and the midpoint are projected through the UCSC liftOver chain of the focal assembly.
  P  orthologous sequence present: at least 12 of 15 probes on each flank lie on one chain (a chain is collinear
     and single-stranded by construction) and the midpoint lies on that chain
  E  callable empty interval: flanks as above, no aligned block at the midpoint, and the distance between the
     innermost flank probes in the comparison genome equals the source distance minus the fragment length to
     within 40 bp (the tolerance of the core's short-gap screen)
  D  different occupied interval: flanks as above, midpoint unaligned, comparison interval more than 40 bp longer
  U  unknown: anything else (missing or split flanks, several chains, midpoint on another chain, shortened
     interval). Unknown is never read as absence.
Comparison genomes: human - rheMac10 (close), calJac4 (deeper primate), mm10 (other lineage), canFam3 (outgroup);
mouse - rn6 (close), speTri2 (deeper rodent), hg38 (other lineage), canFam3 (outgroup).
Histories are scored by parsimony on the tree (((focal, close), deep), other), outgroup) with D and U free.
A locus with no callable genome outside the focal lineage (other lineage and outgroup both unknown) is
unresolved whatever the cheapest history, because "always present" would then win without any evidence.
Gain costs 1, 2 and 5 relative to a loss are the work order's scenarios; "precise_loss_costly" (loss 5, gain 1)
is an additional, clearly post hoc scenario motivated by the fact that an LTR element is not removed without
trace. Reverse chains exist here only between hg38 and mm10, so reciprocal return is tested for that pair only.
Run: python agent/ancestry.py
"""
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

import replicate as rp
from common import CACHE, ERV_FAMILIES, EXT, OUT, RUN, chrom_sizes, dump, load_chain, map_points

TARGETS = {"h": dict(close=("rheMac10", CACHE / "hchain"), deep=("calJac4", EXT / "hg38ToCalJac4.over.chain.gz"),
                     other=("mm10", EXT / "hg38ToMm10.over.chain.gz"),
                     out=("canFam3", EXT / "hg38ToCanFam3.over.chain.gz")),
           "m": dict(close=("rn6", CACHE / "mchain"), deep=("speTri2", EXT / "mm10ToSpeTri2.over.chain.gz"),
                     other=("hg38", EXT / "mm10ToHg38.over.chain.gz"),
                     out=("canFam3", EXT / "mm10ToCanFam3.over.chain.gz"))}
ROLES = ("close", "deep", "other", "out")
OFF = 5 + 10 * np.arange(15)                              # probe offsets from a fragment boundary
SCENARIOS = {"gain1": (1, 1), "gain2": (2, 1), "gain5": (5, 1), "precise_loss_costly": (1, 5)}


def states_for(sites, blocks):
    """State code per site (P, E, D, U) and the midpoint's unique projection (query-name code, forward pos)."""
    n = len(sites)
    state = np.full(n, "U", dtype="<U1")
    qn_mid, pos_mid = np.full(n, -1, np.int64), np.full(n, -1, np.int64)
    for c, idx in sites.groupby("chrom").indices.items():
        a, b = sites.start.to_numpy()[idx], sites.end.to_numpy()[idx]
        mid = (a + b - 1) // 2
        # 15 probes left of the start (a-145 ... a-5) and 15 right of the last base (b+4 ... b+144)
        t = np.c_[a[:, None] - OFF[::-1][None, :], b[:, None] - 1 + OFF[None, :]]
        flat = np.clip(t.ravel(), 0, None)
        k, cid, qn, st, q, fwd = map_points(blocks.get(c), flat)
        cid, q = cid.reshape(t.shape), q.reshape(t.shape)
        cnt = np.where(cid >= 0, (cid[:, :, None] == cid[:, None, :]).sum(2), 0)       # votes for each probe's chain
        star = cid[np.arange(len(a)), cnt.argmax(1)]
        on = (cid == star[:, None]) & (star[:, None] >= 0)
        anchored = (on[:, :15].sum(1) >= 12) & (on[:, 15:].sum(1) >= 12)
        jl = 14 - np.argmax(on[:, 14::-1], 1)                                          # innermost left probe on chain
        jr = 15 + np.argmax(on[:, 15:], 1)
        r = np.arange(len(a))
        ds, dq = t[r, jr] - t[r, jl], q[r, jr] - q[r, jl]
        resid = dq - (ds - (b - a))
        km, cm, qm, sm, _, fm = map_points(blocks.get(c), mid)
        s = np.full(len(a), "U", dtype="<U1")
        s[anchored & (cm == star) & (cm >= 0)] = "P"
        s[anchored & (km == 0) & (np.abs(resid) <= 40)] = "E"
        s[anchored & (km == 0) & (resid > 40)] = "D"
        state[idx], qn_mid[idx], pos_mid[idx] = s, qm, fm
    return state, qn_mid, pos_mid


def parsimony_tables():
    """For each pattern of (close, deep, other, out) states in {P, E, ?}: is the insertion placed after (0) or
    before (1) the primate-rodent split, and on which branch the gain falls when it is placed after."""
    edges = (("N1", "focal"), ("N1", "close"), ("N2", "N1"), ("N2", "deep"), ("N3", "N2"), ("N3", "other"),
             ("root", "N3"), ("root", "out"))
    out = {}
    for name, (gain, loss) in SCENARIOS.items():
        tab = {}
        for pat in itertools.product("PE?", repeat=4):
            best = {0: (np.inf, set()), 1: (np.inf, set())}
            free = [r for r, v in zip(ROLES, pat) if v == "?"]
            for inner in itertools.product((0, 1), repeat=4):
                node = dict(zip(("N1", "N2", "N3", "root"), inner), focal=1)
                node.update({r: 1 if v == "P" else 0 for r, v in zip(ROLES, pat) if v != "?"})
                cost = 0
                for p_, ch in edges:
                    if ch in free:
                        continue                              # an unknown leaf copies its parent at no cost
                    cost += gain if node[p_] < node[ch] else loss if node[p_] > node[ch] else 0
                b = best[node["N3"]]
                if cost < b[0]:
                    best[node["N3"]] = (cost, {inner[:2]})
                elif cost == b[0]:
                    b[1].add(inner[:2])
            c0, c1 = best[0][0], best[1][0]
            cls = "post_split_gain" if c0 < c1 else "pre_split_presence" if c1 < c0 else "unresolved"
            if pat[2] == "?" and pat[3] == "?":
                cls = "unresolved"                            # no callable genome outside the focal lineage
            branch = ""
            if cls == "post_split_gain":
                kinds = {"lineage stem" if n2 else "after deeper relative" if n1 else "terminal"
                         for n1, n2 in best[0][1]}
                branch = kinds.pop() if len(kinds) == 1 else "ambiguous"
            tab["".join(pat)] = (cls, branch)
        out[name] = tab
    return out


def main():
    sizes = {sp: chrom_sizes(sp) for sp in "hm"}
    base = {sp: rp.annotate(sp) for sp in "hm"}
    S, kept, names = {}, {}, {}
    for sp in "hm":
        t = pd.read_csv(RUN / f"{sp}_distal_erv.tsv", sep="\t")
        t = t[t.dist < 50000].reset_index(drop=True)
        for role in ROLES:
            label, path = TARGETS[sp][role]
            blocks, qnames = load_chain(path, set(sizes[sp]))
            st, qn, pos = states_for(t, blocks)
            t["state_" + role] = st
            print(sp, role, label, pd.Series(st).value_counts().to_dict(), flush=True)
            if role == "other":
                t["other_chrom"] = [qnames[i] if i >= 0 else "" for i in qn]
                t["other_pos"] = pos
                kept[sp], names[sp] = blocks, qnames
            del blocks
        S[sp] = t
    # ---- hg38 <-> mm10: reciprocal return and the repeat annotation at the projected midpoint
    for sp, op in (("h", "m"), ("m", "h")):
        t = S[sp]
        erv_o = rp._cache["erv", op]                         # every LTR row of ERV1/ERVK/ERVL in the other genome
        elig = S[op]
        t["other_erv"], t["other_eligible_gene"], t["reciprocal"] = "", "", False
        mid = ((t.start + t.end - 1) // 2).to_numpy()
        for c, idx in t[t.other_pos >= 0].groupby("other_chrom").indices.items():
            rows = t.index[t.other_pos >= 0][idx]
            p = t.other_pos.to_numpy()[rows]
            if c not in sizes[op]:
                continue
            e = erv_o[erv_o.chrom == c].sort_values("start")
            i = np.searchsorted(e.start.to_numpy(), p, "right") - 1
            hit = (i >= 0) & (p < e.end.to_numpy()[np.maximum(i, 0)])
            t.loc[rows[hit], "other_erv"] = e.name.astype(str).to_numpy()[i[hit]]
            g = elig[elig.chrom == c].sort_values("start")
            i = np.searchsorted(g.start.to_numpy(), p, "right") - 1
            hit = (i >= 0) & (p < g.end.to_numpy()[np.maximum(i, 0)])
            t.loc[rows[hit], "other_eligible_gene"] = g.gene.to_numpy()[i[hit]]
            k, cid, qn, st, q, fwd = map_points(kept[op].get(c), p)
            back = np.array([names[op][j] if j >= 0 else "" for j in qn])
            t.loc[rows, "reciprocal"] = (back == t.chrom.to_numpy()[rows]) & (np.abs(fwd - mid[rows]) <= 20)
    del kept
    # ---- parsimony classes
    tabs = parsimony_tables()
    for sp in "hm":
        t = S[sp]
        pat = t[["state_" + r for r in ROLES]].replace({"D": "?", "U": "?"}).agg("".join, axis=1)
        for name, tab in tabs.items():
            t["class_" + name] = pat.map(lambda x: tab[x][0])
        t["branch_gain1"] = pat.map(lambda x: tabs["gain1"][x][1])
        t["shared_evidence"] = (t.state_other == "P") | (t.other_erv != "")
        t.insert(0, "species", sp)
    allst = pd.concat([S["h"], S["m"]], ignore_index=True)
    allst.to_csv(OUT / "ancestry_states.tsv.gz", sep="\t", index=False)

    # ---- branch support and attrition by family, divergence and activity
    rows = []
    for sp in "hm":
        t = S[sp]
        t["div_tertile"] = pd.qcut(t.divergence, 3, labels=["low", "mid", "high"]).astype(str)
        for by, col in (("all", None), ("family", "clade"), ("divergence tertile", "div_tertile"), ("marked", "active")):
            for key, g in ([("all", t)] if col is None else t.groupby(col)):
                r = dict(species=sp, by=by, group=str(key), fragments=len(g))
                for role in ROLES:
                    v = g["state_" + role].value_counts()
                    r.update({f"{role}_{s}": int(v.get(s, 0)) for s in "PEDU"})
                for name in SCENARIOS:
                    v = g["class_" + name].value_counts()
                    r.update({f"{name}_{k}": int(v.get(k, 0)) for k in ("post_split_gain", "pre_split_presence",
                                                                        "unresolved")})
                r["shared_evidence"] = int(g.shared_evidence.sum())
                r["reciprocal_among_other_P"] = int((g.reciprocal & (g.state_other == "P")).sum())
                rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "branch_support.tsv", sep="\t", index=False)

    # ---- screens on mark-blind evidence tiers (opportunity sets rebuilt at each tier)
    pairs = pd.read_csv(RUN / "unique_pairs.tsv", sep="\t")
    tiers = {"all eligible fragments": lambda t: np.ones(len(t), bool),
             "shared-ancestry evidence removed": lambda t: ~t.shared_evidence.to_numpy(),
             "shared-ancestry evidence only": lambda t: t.shared_evidence.to_numpy(),
             "callable empty site in the other lineage": lambda t: (t.state_other == "E").to_numpy()}
    for name in SCENARIOS:
        tiers[f"post-split gain, {name}"] = lambda t, n=name: (t["class_" + n] == "post_split_gain").to_numpy()
    trows = []
    for label, sel in tiers.items():
        ann = {}
        for sp in "hm":
            t = S[sp][sel(S[sp])]
            key = pd.MultiIndex.from_frame(t[["chrom", "start", "end"]])
            e = base[sp]["erv"]
            ann[sp] = dict(base[sp], erv=e[pd.MultiIndex.from_frame(e[["chrom", "start", "end"]]).isin(key)])
        rec = rp.cohort(pairs, ann)
        if len(rec) == 0:
            trows.append(dict(tier=label, N=0, note="no two-sided opportunities"))
            continue
        f = rp.fit(rec)
        low = f["expected"] < 20 or (f["power_OR2"] or 0) < 0.8
        trows.append(dict(tier=label, h_fragments=int(sel(S["h"]).sum()), m_fragments=int(sel(S["m"]).sum()),
                          **{k: f[k] for k in ("N", "H", "M", "both", "expected", "OR", "lo95", "hi95", "p_two",
                                               "power_OR2", "excess_per_1000")},
                          note="low-information sensitivity" if low else ""))
    pd.DataFrame(trows).to_csv(OUT / "ancestry_tiers.tsv", sep="\t", index=False)

    # ---- the jointly marked gene pairs of the primary screen
    co = pd.read_csv(RUN / "coincident.tsv", sep="\t")
    act = {sp: S[sp][S[sp].active == 1] for sp in "hm"}
    orth = dict(zip(co.h, co.m)), dict(zip(co.m, co.h))
    jr = []
    for _, r in co.iterrows():
        a, b = act["h"][act["h"].gene == r.h], act["m"][act["m"].gene == r.m]
        rec = dict(h=r.h, m=r.m, symbol=r.symbol, h_marked=len(a), m_marked=len(b),
                   same_sequence=bool((a.other_eligible_gene == r.m).any() or (b.other_eligible_gene == r.h).any()),
                   h_shared_evidence=int(a.shared_evidence.sum()), m_shared_evidence=int(b.shared_evidence.sum()))
        for name in SCENARIOS:
            ha = (a["class_" + name] == "post_split_gain").any()
            mb = (b["class_" + name] == "post_split_gain").any()
            rec["category_" + name] = ("same ancestral sequence" if rec["same_sequence"] else
                                       "separate gains supported" if ha and mb else "unresolved")
        jr.append(rec)
    jr = pd.DataFrame(jr)
    jr.to_csv(OUT / "ancestry_joint_pairs.tsv", sep="\t", index=False)
    summary = dict(joint_pairs=len(jr), same_sequence=int(jr.same_sequence.sum()),
                   categories={n: jr["category_" + n].value_counts().to_dict() for n in SCENARIOS},
                   targets={sp: {r: TARGETS[sp][r][0] for r in ROLES} for sp in "hm"},
                   fragments={sp: len(S[sp]) for sp in "hm"})
    dump(OUT / "ancestry.json", summary)
    print(pd.DataFrame(rows)[lambda d: d.by.isin(["all", "marked"])].T.to_string())
    print(pd.DataFrame(trows).round(4).to_string())
    print(summary)


if __name__ == "__main__":
    main()
