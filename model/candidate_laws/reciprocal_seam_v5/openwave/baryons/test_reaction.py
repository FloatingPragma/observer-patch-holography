"""The primary reaction span, neutral contrasts and optional phase comparison."""

import json
from itertools import combinations_with_replacement, product
from math import pi
from pathlib import Path

import pytest
from sympy import Matrix, ones, zeros

from . import reaction as r


def test_every_primary_and_neutral_span():
    u = r.change((0, 6), (4, 5))
    assert r.reactions() == [u, (0,) * 7]
    for a, b, e in product(range(7), range(7), (-7, 0, 11)):
        for t in r.v.write(a, b, e):
            assert r.change((a, b), (t.left, t.right)) in r.reactions()
            assert t.flux - e == r.v.Q[t.left] - r.v.Q[a] == r.v.Q[b] - r.v.Q[t.right]
    # Give the observer every neutral contrast, even unregistered joint analysers.
    rows = [u, r.change((1,), (2,)), r.change((1,), (3,)), r.change(r.U, (1, 2, 3, 5))]
    m = Matrix(rows)
    hidden = Matrix.hstack(ones(7, 1), Matrix(r.v.LOADS), Matrix(r.v.Q))
    assert m.rank() == 4 and hidden.rank() == 3 and m * hidden == zeros(4, 3)
    for size in range(1, 5):
        neutral = [
            word
            for word in combinations_with_replacement(range(1, 6), size)
            if sum(r.v.Q[i] for i in word) == 0
        ]
        assert len(neutral) == (11 if size == 4 else 1)
        if size == 4:
            assert Matrix([r.change(r.U, w) for w in neutral]).rank() == 3
    old = Matrix([0, 0, 0, 0, 1, -1, 0])
    assert m * old == Matrix([0, 0, 0, -5])
    mobile = Matrix([r.change((4, 4, 5), (4, 5, 5))])
    assert mobile * hidden == Matrix([[0, 0, -3]])


def test_full_receipt():
    run = r.report()
    expected = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    for key in ("calibration", "prediction", "supplied_ports"):
        got, ref = run.pop(key), expected.pop(key)
        assert got.keys() == ref.keys()
        for k in got:
            assert got[k] == pytest.approx(ref[k], abs=2e-12, rel=0)
    key = "last_positive_per_equal_sum"
    assert run.pop(key) == pytest.approx(expected.pop(key), abs=2e-12, rel=0)
    assert run == expected


def test_native_flight_and_conditional_fringe():
    data = r.report()
    cal, ports = data["calibration"], data["supplied_ports"]
    assert cal["g"] == pytest.approx(pi / 4, abs=1e-13, rel=0)
    assert cal["chi"] == pytest.approx(1 / 108, abs=1e-13, rel=0)
    assert cal["strict"] > 0.526 and abs(cal["copied"] - 0.5) < 1e-13
    predicted = complex(*data["prediction"]["return"])
    sharp = data["last_positive_per_equal_sum"]
    assert abs(2 * sharp + abs(predicted) ** 2 - 1) < 1e-13
    for control, sign in (("ordinary", 1), ("copied", 0), ("shift", -1)):
        a, b, c, d = ports[control]
        assert abs(complex(a - b, c - d) - sign * predicted) < 1e-13
        assert max(abs(a + b + sharp - 1), abs(c + d + sharp - 1)) < 1e-13
    for word, links, _ in r.quartet():
        assert sum(r.v.Q[i] for i in word) == 0
        assert links == tuple(sum(r.v.Q[i] for i in word[:j]) for j in (1, 2, 3))
