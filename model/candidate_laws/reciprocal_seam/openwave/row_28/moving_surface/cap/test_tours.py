"""Check the timing exclusion and the stationary, displaced receiver control."""

from fractions import Fraction as Q
import json
from math import acosh, cosh, sinh, sqrt
from itertools import combinations

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.cap import (
    tours,
)


def test_unlocated():
    rec = tours.record()
    assert rec == json.loads((tours.HERE / "tours.json").read_bytes())
    lo = Q(rec["shortest_chord_lower"])
    upper = Q(rec["mean_upper"])
    assert 4 * lo * lo / 3 > Q("1.124924")
    assert upper < Q("1.000842")
    assert (lo - Q(".05213")) ** 2 > 3 * upper / 4


def test_off_centre_and_unequal_clocks():
    # Unit optical hyperboloid. A boost moves the receiver away from the origin.
    directions = np.array([[1, 0, 0], [0, 1, 0], [0.2, 0.4, -sqrt(0.8)]])
    metric = np.diag([1.0, -1.0, -1.0, -1.0])
    for x, z in ((0.1, 0.0), (0.4, 1.0), (3.0, 2.0), (1.0, -4.0)):
        boost = np.eye(4)
        boost[:2, :2] = [[cosh(z), sinh(z)], [sinh(z), cosh(z)]]
        receiver = boost[:, 0]
        marks = np.column_stack((np.full(3, cosh(x)), directions * sinh(x))) @ boost.T
        r = marks[:, 0] / receiver[0]
        dots = marks @ metric @ marks.T
        np.testing.assert_allclose(marks @ metric @ receiver, cosh(x))
        ts = [acosh(dots[i, j]) / (2 * x) for i, j in combinations(range(3), 2)]
        a = sum(sinh(t * x) ** 2 for t in ts) / 3
        assert a <= 3 * r.mean() * sinh(x / 2) ** 2 + 1e-12
        assert min(ts) < 0.5 or 4 * min(ts) ** 2 <= 3 * r.mean()
        g = 1 - (dots - 1) / sinh(x) ** 2
        b = (r - cosh(x)) / sinh(x)
        # Recover the physical curvature-radius factor at this optical scale.
        np.testing.assert_allclose(
            1 - b @ np.linalg.solve(g, b), 1 / receiver[0] ** 2, atol=1e-10
        )
        if z:
            assert len(set(r)) == 3
