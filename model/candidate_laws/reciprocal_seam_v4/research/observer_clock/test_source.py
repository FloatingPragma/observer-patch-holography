"""Replay the actions, detector and source comparisons as a single evidence set."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import pytest

from ...runner import check
from . import change, joint, matter, receiver, visitor, weights


def saved(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


@pytest.mark.parametrize("module", [change, joint, matter, receiver, visitor, weights])
def test_replay(module):
    check(module.read(), saved(module))


def test_rank():
    records = saved(joint)
    assert sum(t["paths"] for t in records["levels"]) == 103
    for row in records["levels"]:
        for pulse in row["samples"]:
            a, b, d = map(Fraction, pulse["gram"])
            assert a * d >= b * b and a + d > 0
            assert pulse["rank"] == 1 + int(a * d != b * b)


def test_distinct_remote_answers():
    r = saved(receiver)
    assert set(r["receiver"]).isdisjoint(r["trial"]["owners"])
    gap = min(abs(a - b) for a, b in combinations(map(Fraction, r["home_report"]), 2))
    assert gap == Fraction(2, 29)
    assert len(set(r["parked"])) == 1
    k = r["counts"].index(4)
    p = r["records"]["full"][k][0]
    assert abs(p[0] - r["records"]["erased"][k][0][0]) > 0.24
    assert abs(p[2] - r["records"]["full"][k][1][2]) > 0.33
