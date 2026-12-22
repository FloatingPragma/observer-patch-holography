"""Follow-up count replay and an enclosure including opening arithmetic."""

import json
from fractions import Fraction

import pytest

from . import selection as sel, test_roll as t
from .roll import step


def test_replay():
    saved = json.loads(sel.OUTPUT.read_text())
    starts = dict(sel.candidate.STARTS)
    data = sel.run()
    assert sel.candidate.STARTS == starts
    assert data == saved
    cases = data["cases"]
    assert cases["rise"]["gap"][0] > 0.002
    assert cases["positive"]["gap"][1] < -0.058
    a, b = cases["null"]["gap"]
    assert -0.001 < a < 0 < b < 0.001
    for case in cases.values():
        assert len(case["trials"]) == 7
        for trial in case["trials"]:
            assert trial["home"]["last_repair"] == 37
            assert trial["home"]["active_sha256"] == trial["relay"]["active_sha256"]


def test_opening_error_and_integration():
    # Enclose even the irrational null input plus binary64 preparation errors.
    data = json.loads(sel.OUTPUT.read_text())
    du, h = t._spacing(3)
    for name, case in data["cases"].items():
        if name == "null":
            p = Fraction(case["p"])
            assert (
                (p + Fraction(1, 2**52)) ** 2
                < Fraction(25 * 369, 128**2)
                < (p - Fraction(1, 2**52)) ** 2
            )
        for trial in case["trials"]:
            q, p = sel.opening(case["p"], trial["beta"])
            x, y = [t._widen(t._point(z), 1, 2**49) for z in (q, p)]
            for _ in range(37):
                q, p, integral, halt = step(q, p, du)
                assert not halt
                area = (0, 0)
                for _ in range(t.SPLIT):
                    x, y, increment = t._advance(x, y, h)
                    assert x[0] * 10 > 9 * t.B and x[1] ** 2 < 8 * t.B * t.B
                    area = t._add(area, increment)
                assert max(abs(t._point(integral)[0] - n) for n in area) * 10**9 < t.B


def test_unmatched_controls():
    with pytest.raises(ValueError, match="not bracketed"):
        sel.calibrate(lambda beta: (0, 1))
    with pytest.raises(ValueError, match="convexity"):
        sel.held_interval(
            {
                None: (0, 0),
                sel.LOW: (0, 0),
                sel.HIGH: (0, 0),
                -0.04: (3, 3),
                -0.03: (1, 1),
            },
            -0.04,
            -0.03,
        )
