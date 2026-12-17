"""Independent spectral, endpoint and minimality controls for the inverse."""

from fractions import Fraction as F

import pytest
import sympy as sy

from . import rail_aperture as ap
from . import rail_radial as rr
from .rail_motion import read


def test_common_polynomial():
    got = rr.make()
    assert got == read("rail_radial")
    # Compute the determinant directly from the original electric operator.
    p = sy.Matrix(ap.setup()[-1])
    x, z = sy.symbols("x z")
    q = (18 * sy.eye(27) - p.T * p).charpoly(x).as_poly()
    visible = q.exquo(sy.Poly((x - 12) * (x - 11), x))
    check = sy.Poly(
        sum(
            v * z**i * (1 + 81 * z * z) ** (25 - i)
            for i, v in enumerate(visible.all_coeffs())
        ),
        z,
    )
    assert check.all_coeffs()[::-1] == got["common_denominator"]
    for row in got["decoders"].values():
        assert (
            not row["uniform_links"]
            and len(row["d"]) == 25
            and all(F(v) > 0 for v in row["k"])
        )


def test_last_diagonal_is_necessary():
    d = [F(v, 12) for v in (4, -5, 8, -2, 7)]
    k = [F(i * i, 144) for i in (3, 5, 1, 4)]
    r = rr.readout(d, k, 14)
    assert rr.peel(r, 5) == (d, k)
    s = rr.readout(d[:-1] + [d[-1] + 1], k, 14)
    assert s[:9] == r[:9] and s[9] - r[9] == F(3 * 5 * 1 * 4, 12**4) ** 2
    with pytest.raises(ValueError):
        rr.peel(r[:9], 5)
    with pytest.raises(ValueError):
        rr.peel([1, 0, -1, 0], 2)
    with pytest.raises(ValueError):
        rr.peel([-1, 1], 1)


def test_reciprocal_cross_calibration():
    d = [F(1), F(-2, 5), F(3, 7)]
    k = [F(2, 7), F(5, 13)]
    h = [F(3), F(-1), F(2)]
    x = [F(1), F(-2), F(9)]
    cross = [
        sum(a * b for a, b in zip(v, h, strict=True))
        for v in rr.waves(d, k, [F(1), 0, 0], 3)
    ]
    assert rr.port(d, k, cross) == h
    y = [v[0] for v in rr.waves(d, k, x, 3)]
    assert rr.decode(d, k, y) == x
    with pytest.raises(ValueError):
        rr.decode(d, k, y[:2])
