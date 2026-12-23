"""A matched event training set followed by shuffled releases at unseen sites."""

import json
from pathlib import Path

import pytest

from .registration import Change, align, collect, identify, index


def test_independent_registration():
    d = collect()
    assert d == json.loads(Path(__file__).with_name("registration.json").read_text())
    assert d["frames"] == dict(pairs=342, additional=2898, triangles=969)
    for batch, count in (("training", 270), ("unseen", 876)):
        s = d[batch]["scores"]
        assert (
            s["read"]
            == s["eligible"]
            == s["first"]
            == s["following"]
            == s["correct_step"]
            == count
        )
        assert s["ties"] == 0
    m = d["matches"]
    assert m["right"] == m["predictions"] == m["eligible"] == 7728
    assert m["wrong"] == m["unmatched"] == m["ties"] == m["range_unique"] == 0
    assert m["swapped_wrong"] == 2928 and m["swapped_right"] == 300
    assert not d["other"]["scores"]["read"] and not d["other"]["scores"]["ties"]


def test_ties_and_rejection():
    assert align([(4, 0), (5, 0)], [(3, 0), (4, 0)]) == (None, 0)
    with pytest.raises(ValueError, match="Incompatible"):
        align([(4, 0), (5, 0)], [(3, 0), (6, 0)])
    with pytest.raises(ValueError, match="transfer"):
        align([(1, 0), (3, 1), (3, 0)], [(1, 0), (3, 1), (3, 1)])
    book, _ = index([None, (3, 1), (3, 1)])
    assert list(identify([(4, 1)], Change(0, False, (-1, 0)), book)) == [
        (0, (3, 1), [1, 2])
    ]
