"""Causal intervals, the continuum calibration control and two false matches."""

from fractions import Fraction as F
import json
from math import cosh, log, tanh

import sympy as sp

from . import diamond_capacity as d


def test_two_archives_and_all_dependencies():
    data = d.report()
    assert data == json.loads(d.OUT.read_bytes())
    assert data["events"] == [456, 243531, 1038947815]
    assert F(data["relative_error_lower_bound"]) > F(7294, 10000)
    # Check the small diamond by taking the intersection of forward and
    # backward cones at every intervening layer on the actual shell counts.
    shells = d.shells(2582)
    assert sum(sum(shells[: 1 + min(i, 16 - i)]) for i in range(17)) == 456
    assert d.interval(shells, 64, centre=64) == 243529 + 2


def test_detector_accepts_flat_and_static_patch():
    assert d.lower_error([s**4 for s in d.HALVES]) == 0
    for radius in (16, 128, 1024):
        x = [s / radius for s in d.HALVES]
        volumes = [log(cosh(z)) - tanh(z) ** 2 / 2 for z in x]
        assert d.lower_error(volumes) == 0


def test_diamonds_and_two_false_matches():
    # Divide areas and volumes by 4π. Keep every concentric diamond.
    a, s, t = sp.symbols("a s t", real=True)
    for h, area_rim, volume in [
        (a**2 * (1 - a**2), 1, 1 / sp.Integer(3) + 2 * t / 35),
        (a**2 * (a**2 - sp.Rational(5, 7)), (1 + 2 * t / 7) ** 2, sp.Rational(1, 3)),
    ]:
        gain = 1 + t * h
        lapse = 1 / gain
        area = a**2 * gain**2
        ball = sp.integrate(sp.cancel(lapse * area), (a, 0, 1))
        diamond = 2 * sp.integrate((s - a) * area * lapse**2, (a, 0, s))
        assert diamond == s**4 / 6
        inferred = sp.diff(diamond, s, 2).subs(s, a) / (2 * lapse**2)
        assert sp.cancel(inferred - area) == 0
        assert sp.expand(area.subs(a, 1) - area_rim) == 0
        assert sp.expand(ball - volume) == 0
