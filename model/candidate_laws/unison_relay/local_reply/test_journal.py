"""Committed local feedback, two causally distinct paths and audit controls."""

from copy import deepcopy
import json

import numpy as np
import pytest

from ...unison_reply import packet
from . import journal, runs


def test_complete_local_audit():
    result = journal.report()
    assert result == json.loads((runs.HERE / "journal.json").read_bytes())
    p = result["by_panel"]
    assert p["fixed"]["fires"] == [[11, 1], [38, 1]]
    assert p["random"]["fires"] == [[38, 1]]
    assert sum(group["live"] for group in p.values()) == 2252
    assert sum(group["strictly_before_stop"] for group in p.values()) == 1752
    for panel, x in p.items():
        assert x["groups"] == 64
        assert x["unused_B_pairs"] + x["feedback_changes"] == 128
        assert x["transferred_only_when_enabled"] == x["fires"]
        assert x["answers"] == []
        for key, w in x["witnesses"].items():
            assert w["same_live_at_1"]
            assert w["sign_12_on_2"] == 0 and w["sign_12_on_3"] == [0, -1]
            assert w["words_12_on_2"][-1] == 10
            assert all(t is None or t > 3 for t in w["first_at_1"].values())
            first = None if key == "11-1" else 6 if panel == "fixed" else 5
            assert w["first_at_1"]["close"] == w["first_at_1"]["rate"] == first


def witness():
    key = "fixed-38-1-1"
    with np.load(runs.DATA, allow_pickle=False) as data:
        arm = packet.unpack(data, key)
    return arm, json.loads(runs.BOOK.read_bytes())["cases"][key]


def test_reject_stale_code_root_or_decision():
    arm, row = witness()
    assert journal.observe(arm, row, True)["fire"]
    for k, v in (("code", 40), ("root", row["live"][1]["root"])):
        changed = deepcopy(row)
        changed["live"][3][k] = v
        with pytest.raises(ValueError, match="live receipt"):
            journal.observe(arm, changed, True)
    with pytest.raises(ValueError, match="feedback"):
        journal.observe(arm, row, False)


def test_online_input_and_reference_bound():
    (i, t, h), row = witness()
    # Neither later meters nor later signs are needed to rebuild the live mark.
    earlier = {channel: a[:2] for channel, a in t.items()}
    roots = list(journal.roots(i, earlier, h[:2], 2))
    assert roots[2][12].hex() == row["live"][3]["root"]
    # Follow formal previous-version references, independently of all loads.
    sites = {12}
    for k in range(2, 8):
        assert (1 in sites) == (k == 7)
        sites |= {peer for home in sites for peer in i["neighbors"][home]}
    assert journal.distances(i["neighbors"], 1)[12] == 5
    # The bit was already present as the next contact's incoming load.
    code = journal.front._words(i)[1, 12]
    assert code.tolist() == [28, 10, 10]
    assert journal.vacant(code[0]) and code[1] // 27 == 0 and journal.vacant(code[-1])
