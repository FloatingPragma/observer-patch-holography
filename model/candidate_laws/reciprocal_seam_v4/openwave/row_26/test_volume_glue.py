"""Independent finite controls for a static comparison with fixed matched volumes."""

from fractions import Fraction as Q
from itertools import combinations
import json

import sympy as sp

from . import volume_glue as m


def test_chart_and_every_intersection():
    result = m.run()
    assert result == json.loads(m.OUT.read_bytes())
    d, panel, points = m.records()
    assert d["receivers"][0] == 1597151118 and len(points) == 7
    # Four optical references uniquely mark locations, including a signed x axis.
    assert sp.Matrix(points[1:4]).det() != 0
    radii = result["optical_radii"]
    for i, j in combinations(range(7), 2):
        v = sp.Matrix(points[i]) - sp.Matrix(points[j])
        assert sp.ceiling(v.norm() / 1000) == panel["direct_records"][i][j]
    for p, r in zip(points, radii, strict=True):
        for x in (0, 375):
            assert (
                sum((a - b) ** 2 for a, b in zip(p, (x, 0, 0), strict=True))
                < (1000 * r - 125) ** 2
            )
    assert 2 * 125 < 375
    assert m.ALPHA * (Q(1, 8) + Q(1, 64)) < Q(1, 50)


def test_local_jet_and_held_boxes():
    x, y, z = xyz = sp.symbols("x y z")
    a, w = map(sp.Rational, (m.ALPHA, m.W))
    assert 3 * w * w < Q(1, 16) ** 2
    # ||Hess(Omega³)|| <= 6 Omega ||grad Omega||² + 3 Omega² ||Hess Omega||.
    assert 6 * Q(51, 50) * (a * Q(9, 8)) ** 2 + 6 * a * Q(51, 50) ** 2 < 1
    for row in m.run()["profiles"]:
        omega = 1 + row["sign"] * a * (x + x * x + y * y + z * z)
        lap = sum(omega.diff(v, 2) for v in xyz)
        assert -6 * lap == sp.Rational(row["scalar_curvature"])
        assert -omega.diff(x).subs(x, 0) == sp.Rational(row["acceleration_x"])
        assert -2 * lap + omega.diff(x).subs(x, 0) ** 2 == sp.Rational(row["G00"])
        odd = omega**3 - omega.subs(x, -x) ** 3
        delta = sp.integrate(odd, (x, 0, w), (y, -w, w), (z, -w, w)) / (4 * w**3)
        assert delta == sp.Rational(row["half_box_difference"])
        assert abs(delta) > Q(117, 10000)
        assert abs(delta + 3 * w * sp.Rational(row["acceleration_x"])) <= w**2
        assert abs(delta) > w**2 + 2 * Q(2, 1000)
