"""Replay the detector experiment, the interval proofs and equality controls."""

import json
from math import exp

from . import design as d
from . import fringe, ranks, read


def load(name):
    return json.loads((d.HERE / name).read_bytes())


def test_intervals():
    data, wait = d.design()
    assert data == load("prediction.json")
    assert wait == load("wait.json")
    assert len(wait) == 36
    for case in data["cases"]:
        for run in case["runs"]:
            assert sorted(run["decoded_in_count_order"]) == [9, 10, 11, 12, 13]
            assert run["margin"] > 1.7e-6
            if run["contrast"]:
                a, b = run["gap_to_colour"]
                assert a > 5e-6 and b > 3.9e-10


def test_unmarked_control():
    raw = ranks.exact()
    assert raw == load("ranks.json")
    assert [r["raw"] for r in raw] == [10, 14]
    assert [r["marked"] for r in raw] == [15, 15]
    from fractions import Fraction

    for r in raw:
        assert sum(Fraction(q) ** 2 for q in r["trace"]).denominator > 1


def test_native_reference():
    shots = read.read()
    assert shots == load("check.json")
    assert 2 * 72 * exp(-2 * read.TRIALS * read.RAD**2) < 1e-6
    assert shots["max_error"] < 7e-7


def test_continuous():
    cases = fringe.check()
    assert cases == load("fringe.json")
    assert len(cases) == 36
    for *_, lo, hi, _ in cases:
        assert 9 - 0.000011 < lo <= 9 <= hi < 9 + 0.000011
