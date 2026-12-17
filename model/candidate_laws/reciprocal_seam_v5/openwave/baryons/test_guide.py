"""Check the shared names, direct link and two conditional length tables."""

import json
from itertools import pairwise

import pytest

from . import guide as g


def test_shared_counts_and_enrolled_chord():
    links, coords, counts = g.registration()
    assert links.keys() == set(pairwise(range(10))) | {(1, 6)}
    assert links[1, 6] == 34
    assert len(set(map(tuple, counts))) == len(set(map(tuple, coords))) == 6
    for i in range(4):
        assert counts[i] == counts[8 - i]
        assert coords[i] == coords[8 - i]


def test_guide_clocks():
    r = g.reading()
    reference = json.loads((g.HERE / "ruler.json").read_bytes())
    assert r["ten"]["contacts"] == [[6, 2], [7, 1, 5], [4, 8, 0], [3]]
    assert r["nine"]["contacts"] == [[6, 2], [7, 1, 5], [4, 0], [3]]
    assert r["shortcut"]["contacts"] == [[0]]
    for guide in ("ten", "nine", "shortcut"):
        for trial, known in zip(
            r[guide]["trials"], reference[guide]["trials"], strict=True
        ):
            sites = trial["sites"]
            sender = sites.index(trial["sender"])
            assert trial["period"] == len(r[guide]["contacts"])
            for hit, target in zip(trial["results"], known["results"], strict=True):
                assert hit["response_first"] == hit["joint_first"]
                lag = hit["response_first"] - trial["first"]
                assert lag == trial["period"] * abs(sites.index(hit["mirror"]) - sender)
                assert abs(hit["contrast_at_joint"]) > 0.000647
                assert hit["joint_probability"] > 3.68e-6
                for k in ("joint_probability", "contrast_at_joint"):
                    assert hit.pop(k) == pytest.approx(target.pop(k), abs=5e-13, rel=0)
    assert r == reference
