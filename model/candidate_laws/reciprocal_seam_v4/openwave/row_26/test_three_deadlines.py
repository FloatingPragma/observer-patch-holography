"""Direct rays, alternative curvature formula, bit readout and independence tests."""

import json
from itertools import product
from math import cosh, sinh, sqrt, tanh

import numpy as np
import pytest
import sympy as s

from . import three_deadlines as t
from .test_rim_threshold import flight


def test_readings_and_window():
    got = t.report()
    saved = json.loads(t.OUT.read_text())
    ref = got["single"]
    assert ref["normalized_slope"] == pytest.approx(
        saved["single"]["normalized_slope"], rel=1e-10
    )
    for src, old in zip(got["sources"], saved["sources"], strict=True):
        assert src["eta_T_sign"] == pytest.approx(old["eta_T_sign"])
        assert src["eta_T_sign"] == pytest.approx(src["eta_T_limit"], rel=0.0011)
    homes, z = t.cover(35)
    assert 4 * z < 0.32 < 4 * t.cover(34)[1]
    assert homes[-1] == t.OUTER
    for r, previous in zip(homes, [t.INNER, *homes[:-1]], strict=True):
        assert t.lowest(r, z) == pytest.approx(previous, abs=2e-14)
    with pytest.raises(ValueError):
        t.forecast(0.251, 0.079)


@pytest.mark.parametrize("r,z", [(t.MIDDLE, t.ZMAX / 3), (t.OUTER, 0.02)])
def test_shooting(r, z):
    # Integrate geodesics for both signs of mass. Includes drift of lapse normalization.
    def diff(eps):
        def measure(e):
            return t.polynomial([flight(r, 2 * j * z, e, True, 3) for j in (1, 2, 3)])

        return (measure(eps) - measure(-eps)) / (2 * eps)

    a = t.contrast(r, z)
    assert (4 * diff(0.0001) - diff(0.0002)) / 3 == pytest.approx(
        a["combination_slope"], rel=3e-7
    )
    # A fixed-angle sample is a serious confounder. A timing or efficiency gain is not.
    p = np.array(a["blank"])
    assert abs(t.polynomial(0.68 * t.probabilities(r, 1.1 * z))) < 1e-17
    assert t.gradient(p) @ p**2 < 0


def test_isotropic_transfer():
    for r, z in ((t.MIDDLE, 0.026), (t.OUTER, 0.021)):
        p = t.probabilities(r, z)
        w = t.gradient(p) * p
        Y = t.y(r)

        def read(g):
            return w @ [t.profile(i * z, g) for i in (1, 2, 3)]

        assert abs(read(lambda u: 2 + u)) < 1e-17
        assert read(lambda u: 2 / sqrt(1 - 1 / (Y * u) ** 2)) == pytest.approx(
            t.contrast(r, z)["combination_slope"], rel=1e-8
        )
        assert read(lambda u: u * u) > 0
        assert read(lambda u: -(u**3)) < 0
        # A profile with competing signs can cancel one setting.
        c = read(lambda u: u**3) / read(lambda u: u**2)
        assert abs(read(lambda u: u**3 - c * u**2)) < 1e-17
        assert (
            abs(
                (t.gradient(t.probabilities(r, z / 2)) * t.probabilities(r, z / 2))
                @ [t.profile(j * z / 2, lambda u: u**3 - c * u**2) for j in (1, 2, 3)]
            )
            > 1e-16
        )


def test_two_independent_clocks():
    p = np.array([0.03, 0.21, 0.4])
    w = np.diff([0, *p, 1])
    bits = np.triu(np.ones((4, 3)))

    def score(a, b):
        return (a[1] - a[0]) * (b[1] - b[0]) - a[0] * b[2]

    assert sum(
        w[i] * w[j] * score(bits[i], bits[j]) for i, j in product(range(4), repeat=2)
    ) == pytest.approx(t.polynomial(p))
    assert (
        abs(sum(w[i] * score(bits[i], bits[i]) for i in range(4)) - t.polynomial(p))
        > 0.01
    )
    assert max(abs(score(a, b)) for a, b in product(bits, repeat=2)) == 1


def test_symbolic_curvature():
    a, e = s.symbols("a e", positive=True)
    y = s.cosh(a)
    z = s.Function("Z")(y)
    f = s.exp(e * z) * s.sinh(a)

    def d(q):
        return s.diff(q, a) * s.exp(-e * z)

    v = s.diff(1 - d(f) ** 2 + f * d(d(f)), e).subs(e, 0)
    assert (
        s.simplify(
            v
            - s.sinh(a) ** 4
            * s.Function("Z")(s.Symbol("u"))
            .diff(s.Symbol("u"), 2)
            .subs(s.Symbol("u"), y)
        )
        == 0
    )
    x = s.Symbol("x", positive=True)
    assert (
        s.simplify(
            s.diff(2 * x / s.sqrt(x * x - 1), x, 2) * (x * x - 1) ** 2
            - 6 * x / s.sqrt(x * x - 1)
        )
        == 0
    )
    # A hinge deeper than every sampled chord has zero weight.
    z = 0.023
    assert t.profile(z, lambda u: max(0, 1 / cosh(2 * z) - u)) == 0
    assert 4 * cosh(z) ** 2 == pytest.approx((sinh(2 * z) / sinh(z)) ** 2)
    assert z / tanh(z) > 1
