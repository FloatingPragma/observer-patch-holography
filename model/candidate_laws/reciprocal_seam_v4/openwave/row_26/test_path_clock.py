"""Direct clock and static conformal controls on the seven supplied positions."""

from fractions import Fraction as Q
from itertools import product
import json

import sympy as sp

from . import path_clock as m
from . import volume_glue as v


def test_threshold_windows():
    d = m.run()
    assert d == json.loads(m.OUT.read_bytes())
    for i, row in enumerate(d["illustrations"]):
        limits = {k: tuple(map(Q, value)) for k, value in row["bounds"].items()}
        for q, alpha, r in product(limits["q"], limits["alpha"], limits["distance"]):
            z = q / alpha
            for k, x in (
                ("lapse", z),
                ("spatial_density", z**3),
                ("optical_mean", (1 - alpha / q) / r),
            ):
                lo, hi = limits[k]
                assert lo <= x <= hi
        lo, hi = limits["optical_mean"]
        if i == 0:
            assert -lo == hi == Q(1, 10224 * 3727)
        elif i == 1:
            assert lo < 0 < hi and max(-lo, hi) < Q(295, 10**10)
        else:
            assert Q(241, 10**10) < lo < hi < Q(831, 10**10)
            assert limits["spatial_density"][0] > Q(100027, 100000)


def test_indistinguishable_clocks_opposite_local_signs():
    _, _, points = v.records()
    assert all(x < 1000000 or x > 3000000 for x, _, _ in points)
    assert points[0] == [0, 0, 0] and points[4] == [3727005, 0, 0]
    d = sp.Rational(3727005, 1000)
    t = sp.Symbol("t")
    bump = 64 * t**3 * (1 - t) ** 3 / 100
    for k in (0, 1, 2):
        assert bump.diff(t, k).subs(t, 0) == bump.diff(t, k).subs(t, 1) == 0
    for z in (1, sp.Rational(5001, 5000)):
        aim = 1 - sp.S.One / z
        base = 1 - aim * (1000 + 2000 * t) / d
        N = 1 / (base + bump)
        a = sp.cancel(N.diff(t) / (2000 * N**2))
        assert sp.integrate(a * 2000, (t, 0, 1)) == aim * 2000 / d
        assert a.subs(t, sp.Rational(1, 4)) < -sp.Rational(1, 100000)
        assert a.subs(t, sp.Rational(3, 4)) > sp.Rational(1, 100000)
        # In uniform optical time the elapsed proper times are lapse times that duration.
        assert (base + bump).subs(t, 0) == base.subs(t, 0)
        assert (base + bump).subs(t, 1) == base.subs(t, 1)
