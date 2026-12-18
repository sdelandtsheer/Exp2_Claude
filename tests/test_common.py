"""Fixtures for the shared routines: interval conventions, the conditional test and the chain mapper."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "agent"))
from common import Cover, conditional_test, excess_per_1000, load_chain, map_points  # noqa: E402


def test_half_open_intervals_and_nesting():
    c = Cover([(1, 7), (2, 3), (10, 12)])
    assert c.contains(np.array([0, 1, 6, 7, 9, 10, 11, 12])).tolist() == [False, True, True, False, False, True,
                                                                         True, False]
    assert c.covered(np.array([0, 5, 6]), np.array([20, 11, 7])).tolist() == [8, 3, 1]


def test_conditional_test_matches_hand_values():
    t = conditional_test(pd.DataFrame(dict(N=[4, 4], H=[2, 2], M=[2, 2], both=[2, 2])))
    assert abs(t["p_enrich"] - 1 / 36) < 1e-12 and t["expected"] == 2.0
    assert conditional_test(pd.DataFrame(dict(N=[4], H=[0], M=[2], both=[0])))["OR"] is None      # degenerate
    assert abs(conditional_test(pd.DataFrame(dict(N=[4], H=[2], M=[2], both=[1])))["OR"] - 1) < 1e-9


def test_excess_is_zero_for_independent_table():
    code = np.zeros(4, int)
    u, v = np.array([1., 1, 0, 0]), np.array([1., 0, 1, 0])
    assert abs(excess_per_1000(code, np.ones(4), u, v)) < 1e-12


def test_chain_mapper_both_strands_and_gaps(tmp_path):
    p = tmp_path / "toy.chain.gz"
    # chain 1: chrA 100-130 -> q1 + strand at 1000, 10 aligned, gap 5/0, 15 aligned
    # chain 2: chrA 200-210 -> q2 - strand (query size 500) starting at 50
    with gzip.open(p, "wt") as f:
        f.write("chain 1 chrA 1000 + 100 130 q1 5000 + 1000 1025 1\n10 5 0\n15\n\n")
        f.write("chain 1 chrA 1000 + 200 210 q2 500 - 50 60 2\n10\n\n")
    blocks, names = load_chain(p, {"chrA"})
    n, cid, qn, st, q, fwd = map_points(blocks["chrA"], [100, 109, 110, 115, 129, 130, 200, 209])
    assert n.tolist() == [1, 1, 0, 1, 1, 0, 1, 1]
    assert fwd.tolist() == [1000, 1009, -1, 1010, 1024, -1, 449, 440]
    assert cid.tolist() == [1, 1, -1, 1, 1, -1, 2, 2] and names == ["q1", "q2"]
