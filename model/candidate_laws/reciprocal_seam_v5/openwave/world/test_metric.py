"""Exact control at the sampled radii and an independent differentiation check."""

from fractions import Fraction as F

import sympy as sp

from . import metric as m


def test_same_input_and_opposite_response():
    result = m.report()
    assert result["home"] == 1557804352
    assert result["radii"] == [4, 3, 2, 1, 0, 1, 2, 3, 4, 5]
    for name, est in zip(
        ("N", "P"), (F("0.025491998454"), F("0.006920594528")), strict=True
    ):
        u, error = m.source(name)
        assert abs(u - est) < error < F("0.0000000011")
        for gain, answers in result["arms"][name]["conditional_accelerations"].items():
            for k, a in zip(result["radii"], answers, strict=True):
                assert F(a) == (-F(gain) * u / (k * k) if k else 0)
                clock, proper, volume, _ = m.responses(k, F(gain) * u)
                assert (clock, proper, volume) == (1, k, 0)


def test_radial_primitive_and_intermediate_clock():
    x, k = sp.symbols("x k", positive=True)
    phi = (x - k) ** 3 * (1 - 16 * (x - k) ** 2) ** 8 / (6 * k)
    f = phi.diff(x) / x
    scale = f.diff(x)
    # Exact antiderivative for the first variation of the volume divided by 4π.
    assert sp.cancel((3 * (x**2 * f - 2 * phi)).diff(x) - 3 * x**2 * scale) == 0
    for expr in (phi, f, scale):
        assert expr.subs(x, k) == 0
        for side in (-1, 1):
            assert expr.subs(x, k + sp.Rational(side, 4)) == 0
    assert scale.diff(x).subs(x, k) == 1 / k**2
    # Between stations, neither the clock nor the range stays fixed.
    point = F(9, 8)
    for expr, v in zip((phi, f, scale, scale.diff(x)), m.jet(point), strict=True):
        assert expr.subs({k: 1, x: sp.Rational(9, 8)}) == v
    assert m.jet(point)[2] == F(-1503, 131072)
    a, b, _, _ = m.responses(point, F(1, 60))
    assert a < 1 and b < point


def test_global_positivity_bound():
    # On each support |t|≤1/4 and r≥3/4, the bump and its derivatives
    # have upper bounds 1, 8*8 and 8*7*8²+8*32 respectively.
    t = F(1, 4)
    dphi = (3 * t**2 + 64 * t**3) / 6
    d2phi = (6 * t + 6 * t**2 * 64 + t**3 * 3840) / 6
    assert d2phi / F(3, 4) + dphi / F(3, 4) ** 2 < 20
