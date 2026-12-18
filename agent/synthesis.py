"""Synthesis of the evidence for the gates (work order section 6): adjusted near-control comparison on a
covariate-balanced subset (5A.4), minimum detectable effects, stability summaries and the provenance table.

Outputs (final/tables): balanced_near.json, gate_metrics.json; final/provenance.tsv.
Run: python agent/synthesis.py      (after replicate.py, nulls.py, covariates.py, ancestry.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from common import EXT, OUT, ROOT, RUN, dump, linked_components, matched_frame
from covariates import ci, paired_boot, std_diff

AUDIT = ROOT / "audit" / "20261218_validation"
ROLE = {"hrna": "reproduction", "mrna": "reproduction", "orth": "reproduction", "human": "reproduction",
        "mouse": "reproduction", "h_external": "additional H3K27ac ChIP (human, GSE208361)",
        "m_external": "additional H3K27ac ChIP (mouse, GSE42207, mm9)", "chain9": "mm10 to mm9 transform",
        "hchain": "comparative context (hg38 to rheMac10)", "mchain": "comparative context (mm10 to rn6)"}
BUILD = {"h": "hg38", "m": "mm10"}


def balanced_near():
    """Paired contrast restricted to ERV-control pairs that agree in GC and mappability (calipers 0.05)."""
    M = matched_frame()
    F, bal = M.copy(), []
    for sp in "hm":
        t = pd.read_csv(OUT / f"position_covariates_{sp}.tsv.gz", sep="\t")
        ok = ((t.gc - t.near_gc).abs() <= 0.05) & ((t["map"] - t.near_map).abs() <= 0.05)
        b = t[ok]
        bal += [dict(species=sp, pairs_all=len(t), pairs_balanced=int(ok.sum()),
                     gc_std_diff=std_diff(b.gc, b.near_gc), map_std_diff=std_diff(b["map"], b.near_map))]
        a = b.groupby("gene").agg(be=("active", "max"), bc=("control_active", "max"), bk=("active", "size"))
        F = F.merge(a.add_prefix(sp + "_"), left_on=sp, right_index=True)
        F[sp + "amount"] = np.select([F[sp + "_bk"] == 1, F[sp + "_bk"] <= 4], [0, 1], 2)
    F["stratum"] = F[[s + t for s in "hm" for t in ("amount", "other", "exp")]].astype(str).agg("".join, axis=1)
    F = F.reset_index(drop=True)
    est, bs = paired_boot(F, [("h_be", "m_be"), ("h_bc", "m_bc")], pd.factorize(F.stratum)[0], linked_components(F))
    return dict(balance=bal, gene_pairs=len(F), joint_ERV=int((F.h_be * F.m_be).sum()),
                joint_control=int((F.h_bc * F.m_bc).sum()),
                ERV=dict(per_1000=float(est[0]), interval=ci(bs[:, 0])),
                control=dict(per_1000=float(est[1]), interval=ci(bs[:, 1])),
                direct=dict(per_1000=float(est[0] - est[1]), interval=ci(bs[:, 0] - bs[:, 1])))


def main():
    bn = balanced_near()
    dump(OUT / "balanced_near.json", bn)
    g = {}
    # minimum detectable effects (two-sided 5%, 80% power) from the component-bootstrap standard deviations
    z = np.load(AUDIT / "specificity_resamples.npz")
    orig = z["original"]                                  # columns: ERV, control, direct, preference
    val = np.load(AUDIT / "resampling.npz")
    g["sd"] = dict(direct=float(orig[:, 2].std(ddof=1)), ERV=float(orig[:, 0].std(ddof=1)),
                   control=float(orig[:, 1].std(ddof=1)), screen=float(val["screen_boot"].std(ddof=1)))
    g["mde_80"] = {k: 2.8016 * v for k, v in g["sd"].items()}
    g["corr_ERV_control_boot"] = float(np.corrcoef(orig[:, 0], orig[:, 1])[0, 1])
    # chromosome stability of the screen and of the paired contrast
    sp_, ct = json.loads((RUN / "spatial.json").read_text()), json.loads((RUN / "contrast.json").read_text())
    for name, d in (("screen", sp_), ("contrast", ct)):
        g[name + "_jackknife"] = {k: dict(low=d[k]["low"], high=d[k]["high"], se=d[k]["jackknife_se"],
                                          min_delete=min(d[k]["by_chrom"].values()),
                                          max_delete=max(d[k]["by_chrom"].values())) for k in "hm"}
    dc = pd.read_csv(RUN / "delete_chr.tsv", sep="\t")
    g["delete_chromosome_excess_positive"] = [int((dc.observed > dc.expected).sum()), len(dc)]
    lr = pd.read_csv(RUN / "leave_repeat.tsv", sep="\t")
    g["leave_repeat_excess_range"] = [float(lr.excess_per_1000.min()), float(lr.excess_per_1000.max())]
    v = json.loads((AUDIT / "validation.json").read_text())
    g["rotation"] = dict(screen_p=v["screen"]["rotations"]["p_two"], screen_movable=v["screen"]["rotations"]["coverage"],
                         contrast_p=v["specificity"]["rotations"]["p_two"])
    s = json.loads((AUDIT / "specificity.json").read_text())
    ps = s["peak_sharing"]
    g["control_resolution"] = {k: dict(matched=ps[k]["matched_positions"], joint=ps[k]["jointly_marked"],
                                       same_peak=ps[k]["same_peak_in_each_mark"],
                                       share=ps[k]["same_peak_in_each_mark"] / ps[k]["jointly_marked"],
                                       median_ac_width=ps[k]["median_ac_width_bp"]) for k in "hm"}
    g["double_discordant"] = s["double_discordant"]
    dump(OUT / "gate_metrics.json", g)
    # provenance of every input
    src = json.loads((RUN / "sources.json").read_text())
    rows = []
    for k, r in src.items():
        build = BUILD.get(k[0], "") if k[1:] in ("sizes", "gtf", "rmsk", "H3K27ac", "H3K4me1", "H3K4me3") else ""
        rows.append(dict(key=k, role=ROLE.get(k, "discovery / coordinates"), url=r["url"], bytes=r["bytes"],
                         sha256=r["sha256"], matches_reference_snapshot=r["matches_initial_snapshot"],
                         retrieved_by="core program" if r.get("resolved") else "direct request, digest-verified",
                         accessed=r["access"], build=build, stage="core"))
    led = pd.read_csv(EXT / "ledger.tsv", sep="\t", header=None, names=["key", "url", "bytes", "sha256", "accessed"])
    for r in led[led.sha256.notna() & (led.key != "DONE")].itertuples():
        rows.append(dict(key=r.key, role="agent analyses (4.6, 5A.4, 5C)", url=r.url, bytes=int(r.bytes), sha256=r.sha256,
                         matches_reference_snapshot="not applicable (first retrieval)",
                         retrieved_by="direct request", accessed=r.accessed, build="", stage="agent"))
    pd.DataFrame(rows).to_csv(ROOT / "final" / "provenance.tsv", sep="\t", index=False)
    print(json.dumps(bn, indent=1))
    print(json.dumps(g, indent=1))


if __name__ == "__main__":
    main()
