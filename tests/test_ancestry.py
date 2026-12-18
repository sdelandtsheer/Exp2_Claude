"""Fixtures for the ancestry caller: one present, one empty, one differently occupied and one unknown locus,
and the parsimony classes of a few hand-checked patterns."""
import gzip
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "agent"))
from ancestry import parsimony_tables, states_for  # noqa: E402
from common import load_chain  # noqa: E402


def test_states_on_toy_chain(tmp_path):
    p = tmp_path / "toy.chain.gz"
    with gzip.open(p, "wt") as f:
        f.write("chain 9 chrA 99999 + 700 1500 qA 99999 + 700 1500 1\n800\n\n")                    # present
        f.write("chain 9 chrA 99999 + 2700 3600 qA 99999 + 5000 5600 2\n300 300 0\n300\n\n")       # empty site
        f.write("chain 9 chrA 99999 + 5700 6500 qA 99999 + 8000 9100 3\n300 200 500\n300\n\n")     # other sequence
    blocks, _ = load_chain(p, {"chrA"})
    sites = pd.DataFrame(dict(chrom="chrA", start=[1000, 3000, 6000, 9000], end=[1200, 3300, 6200, 9300]))
    state, qn, pos = states_for(sites, blocks)
    assert state.tolist() == ["P", "E", "D", "U"]
    assert pos.tolist()[0] == 1099 and pos.tolist()[1:] == [-1, -1, -1]


def test_parsimony_classes():
    t = parsimony_tables()
    # order of the pattern: close, deep, other lineage, outgroup
    assert t["gain1"]["PPPP"][0] == "pre_split_presence"
    assert t["gain1"]["PPEE"] == ("post_split_gain", "lineage stem")
    assert t["gain1"]["PEEE"] == ("post_split_gain", "after deeper relative")
    assert t["gain1"]["EEEE"] == ("post_split_gain", "terminal")
    assert t["gain1"]["??E?"][0] == "unresolved"          # one gain against one loss
    assert t["gain2"]["??EE"][0] == "unresolved" and t["gain5"]["EEEE"][0] == "pre_split_presence"
    assert t["precise_loss_costly"]["??E?"][0] == "post_split_gain"
    assert t["gain1"]["????"][0] == "unresolved" and t["gain1"]["PP??"][0] == "unresolved"
