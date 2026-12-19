"""Verify the packet, chart controls and radar scaling independently."""

from fractions import Fraction as Q
import json
from math import asinh, cosh, hypot, isclose, sinh, sqrt

from . import axis


def test_actual_comparisons():
    result = axis.report()
    assert result == json.loads((axis.HERE / "axis.json").read_bytes())
    assert result["dominant_four"]["pairs"] == 443 * 4
    assert result["weak_repeated"]["pairs"] == 443 * 3


def test_clock_legs():
    rows, proof = axis.four()
    k, d = float(Q(proof["k"])), proof["offset"]
    for i, j in ((15, 16), (16, 109), (109, 110)):
        u0, v0 = map(float, rows[i])
        u1, v1 = map(float, rows[j])
        product = (u1 - u0) * (v1 - v0)
        assert product < (j - i) ** 2 < product * 1.00003
        for n in range(65):
            a = k * (d + u0 + n / 64 * (u1 - u0))
            b = k * (d + v0 + n / 64 * (v1 - v0))
            t = (sinh(a) + sinh(b)) / (2 * k)
            w = sqrt(cosh(a) * cosh(b)) / hypot(1, k * t)
            assert w**2 > 1.00003
            assert isclose(
                w**2 - 1,
                sinh((b - a) / 2) ** 2
                * (1 - sinh((a + b) / 2) ** 2)
                / (1 + (k * t) ** 2),
                abs_tol=1e-14,
            )
    # Same chart fails repeated brackets even if B changes course.
    assert cosh(21 * k / 2) < 2


def test_geodesic_clocks():
    proof = axis.repeated()
    k, d = float(Q(proof["k"])), float(Q(proof["offset"]))

    def radar(j, direction):
        return asinh(sinh(k * (j + 0.5 + d)) + direction * sinh(2)) / k - d

    for j in (67, 68, 69):
        assert 58 < radar(j, -1) < 59 and 78 < radar(j, 1) < 79
    # This continuation restores a comparison missing from the actual graph.
    assert radar(15, 1) < 25
