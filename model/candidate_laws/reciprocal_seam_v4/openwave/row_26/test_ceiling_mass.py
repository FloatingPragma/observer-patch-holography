"""Controls on both the measured input and the conditional geometry."""

from fractions import Fraction as Q
import json

import numpy as np

from . import ceiling_mass as c, two_ceilings as t


def test_receipt_and_margin():
    assert c.read() == json.loads(c.OUT.read_bytes())

    # Machin's formula. Consecutive partial sums bracket each arctangent.
    def p(x, count):
        return sum(Q((-1) ** i, (2 * i + 1) * x ** (2 * i + 1)) for i in range(count))

    assert 3 < 16 * p(5, 6) - 4 * p(239, 3)
    assert 16 * p(5, 7) - 4 * p(239, 2) < c.PI_UP
    d = Q(425, 10**9)
    b = Q(99, 100)
    er, mr, excess = c.floors(d, b).values()
    assert er > Q(3382, 10**11)
    assert mr > Q(13325, 10**11)
    assert excess > Q(13126, 10**11)
    assert c.floors(d / 2, b) == {k: u / 2 for k, u in c.floors(d, b).items()}


def test_every_face_power_at_launch():
    raw = c.read()
    src, g, *_ = t.m.f.cm.chart_data()
    assert raw["manifest_sha256"] == src["manifest_sha256"]
    x, y = g["curl"][t.m.f.SEAMS]
    changed = np.flatnonzero(x**2 + y**2)
    assert changed.tolist() == [33, 40, 41, 49]
    assert not np.any(x * y)
    np.testing.assert_allclose(g["area"][changed], 1, rtol=0, atol=1e-14)
    # Opposite correlations are endpoints. Every other q is affine in them.
    for sign in (-1, 1):
        excess = (x + sign * y) ** 2 / (2000 * g["area"])
        np.testing.assert_allclose(excess[changed], 1 / 2000, rtol=0, atol=1e-17)
        assert abs(excess.sum() - 0.002) < 1e-16


def test_equal_volume_and_area_different_exteriors():
    # Independent integration via trapezoidal rule with extrapolation
    # to degree eight. Exact for both displayed polynomials.
    k = Q(c.controls()["flat_radius"])
    assert 3 * (k * k - 1) > Q(425, 10**9)
    for name, data in c.controls()["controls"].items():

        def U(x):
            return 1 + sum(
                Q(v) * x ** int(n) for n, v in data["U_coefficients"].items()
            )

        def moment(n):
            return sum(3 * Q(i, n) ** 2 * U(Q(i, n)) for i in range(n + 1)) / n - 3 * U(
                1
            ) / (2 * n)

        vals = [moment(2**n) for n in range(5)]
        for scale in (4, 16, 64, 256):
            vals = [(scale * y - x) / (scale - 1) for x, y in zip(vals, vals[1:])]
        assert vals == [k**3]
        assert U(Q(1, 2)) > 1
        assert data["j_at_R"] == 4 * data["j_at_2R"]
        if name == "positive_density":
            assert data["j_at_R"] > 4.99e-7
        else:
            assert data["j_at_R"] == 0
