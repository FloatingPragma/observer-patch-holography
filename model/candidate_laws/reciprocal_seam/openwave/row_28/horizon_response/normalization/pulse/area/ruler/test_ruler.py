"""Independent differentiation, an affirmative control and adversarial errors."""

from fractions import Fraction as Q
import json
from math import asin, exp, log, sqrt

from mpmath import iv
import sympy as sp

from . import read as meter


def test_receipt():
    expected = json.loads((meter.HERE / "record.json").read_text())
    assert meter.read() == expected
    for branch in ("half_radius", "half_exchange"):
        first, last = expected[branch]["tests"]
        assert first["with_error"][1] < last["with_error"][0]
        assert (
            first["missing_contrast_at_nominal_scale_with_error_in_1e121_nats"][0]
            > 3.35
        )
    assert expected["half_radius"]["tests"][0]["with_error"][1] < 0
    assert expected["half_exchange"]["tests"][0]["with_error"][0] > 0


def test_any_four_interior_stops():
    x, w = sp.symbols("x w", positive=True)
    volume = (sp.asin(x) - x * sp.sqrt(1 - x * x)) / 2
    # dx/dt=1-x² with w=sinh t
    for f, target in ((volume, w**2), (x * x, 2 * w)):
        slope = sp.diff(f, x) * (1 - x * x)
        assert (
            sp.simplify(
                slope.subs(x, w / sp.sqrt(1 + w * w)) * (1 + w * w) ** sp.Rational(3, 2)
                - target
            )
            == 0
        )
    bend = sp.diff((1 + w * w) ** sp.Rational(3, 2) / w, w, 2)
    assert sp.simplify(bend * w**3 * sp.sqrt(1 + w * w) - (2 * w**4 + w**2 + 2)) == 0


def test_positive_stationarity_and_one_bad_word():
    # Independent normalization. A constant and a volume term are nuisance parameters.
    xs = [Q(4**n - 1, 4**n + 1) for n in range(1, 5)]
    xy = [float(x) for x in xs]
    vs = [(asin(x) - x * sqrt(1 - x * x)) / 2 for x in xy]
    masses = [exp(7 * x * x - 5 * v) for x, v in zip(xy, vs, strict=True)]

    def scores():
        return [
            (iv.mpf(v), iv.mpf(x * x), iv.mpf(log(mass / sum(masses))))
            for x, v, mass in zip(xy, vs, masses, strict=True)
        ]

    rows = scores()
    for i in (0, 1):
        s = meter.solve(rows[i : i + 3])[2]
        assert 6.99999999 < s and s < 7.00000001
    masses[-1] *= 1.1
    assert meter.solve(scores()[1:])[2] < 6


def test_uniform_subdivision_and_quartering():
    for m in (3, 4):
        # Each nominal face is split into a constant number of equal
        # alternatives on each station. This cannot alter either comparison.
        words = [
            (Q(m**n - 1, m**n + 1), Q(m - 1, 2 * m ** (n + 1))) for n in range(1, 5)
        ]
        for copies in (4, 4**201):
            rows = meter.coordinates([(x, p / copies) for x, p in words], False)
            plain = meter.coordinates(words, False)
            for i in (0, 1):
                s = meter.solve(rows[i : i + 3])[2] - meter.solve(plain[i : i + 3])[2]
                assert -1e-8 < s and s < 1e-8
        if m == 3:
            assert words[0][0] ** 2 * 4**202 == 4**201
