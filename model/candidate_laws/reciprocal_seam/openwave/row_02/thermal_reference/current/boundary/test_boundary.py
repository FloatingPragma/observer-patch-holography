"""Extreme partitions, a grounded reading and unconstrained residuals."""

from itertools import product
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.thermal_reference.current.boundary import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())
Q = sp.Rational


def test_replay():
    assert m.run() == DATA


def test_extremes():
    extremes = []
    for trial in DATA["comparisons"]:
        cols = list(map(Q, trial["local_and_crossings"]))
        vertices = [
            cols[0] + sum(x * y for x, y in zip(weights, cols[1:], strict=True))
            for weights in product((0, 1), repeat=4)
        ]
        assert list(map(str, [min(vertices), max(vertices)])) == trial["interval"]
        extremes.append(vertices)
        for phase in ("initial", "settled"):
            assert max(abs(Q(z)) for z in trial[phase]) <= 3
    eps = Q(1, 256)
    assert (
        min(extremes[0]) - max(extremes[1])
        == Q(11, 196)
        > 4 * 9 * (6 * eps + eps**2) / 36
    )
    M = sp.Matrix(DATA["fixed_donor"]["rows"]).applyfunc(Q)
    assert M[:3, :].rank() == 3
    for j in (0, 1):
        assert M * sp.Matrix([1, 1, j, 1, 0]) == sp.ones(20, 1) * Q(7, 24)


def test_least_work():
    rows = DATA["receiver"]
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in DATA["links"]] for i in rows])
    null = sp.Matrix.hstack(*d.nullspace())
    for trial in DATA["comparisons"]:
        for key, work in [("initial", Q(19, 124)), ("settled", Q(89, 186))]:
            e = sp.Matrix(list(map(Q, trial[key])))
            projected = e - null * (null.T * null).inv() * null.T * e
            assert d * projected == d * e
            assert m.work(projected) == work < m.work(e)
            assert projected.dot(e - projected) == 0
    assert [Q(row["cost"]) for row in DATA["isolated"]] == [
        Q(1, 8),
        Q(3, 14),
        Q(21, 80),
        Q(35, 124),
    ]
