"""Prospective geometry controls. No displacement measurements in the source tape."""

from fractions import Fraction
import json
from math import cos, isclose, log, pi, sin
from pathlib import Path

from scipy.integrate import quad
import sympy as sp


def test_contact_prediction_from_logs():
    data = json.loads(Path(__file__).with_name("class_screen.json").read_text())

    def score(key):
        a, b = map(Fraction, data["uniform"][key])
        return a * log(2) + b * log(3)

    single = score("H")
    margin = score("GH") + score("GI") - single - score("GHI")
    assert isclose(margin / (2 * single), log(27 / 16) / (12 * log(2)))
    assert isclose(margin / (2 * single), 0.06290729, abs_tol=5e-9)
    for triple, target in [("GHI", -0.00212746), ("BFA", -0.00332148)]:
        row = data["colour_entropy_change"][triple]
        delta = -row["high_minus_low"] / (2 * single)
        assert isclose(delta, target, abs_tol=5e-9)
        assert isclose(delta, -row["per_dial"] / (8 * single))


def test_all_passages_of_periodic_slab():
    # Faces separated by half a period. For fixed positive normal speed u
    # the distance to the first positive face is uniform on [0,1]. Every
    # subsequent positive face is one period farther, even after re-entry.
    def count(length, sign, bias):
        def integrand(u):
            crossings = sum(
                min(1, max(0, length * u - i)) for i in range(int(length) + 1)
            )
            return crossings * (1 + sign * bias * u) / 2

        return quad(
            integrand, 0, 1, points=[i / length for i in range(1, int(length) + 1)]
        )[0]

    for length in (0.25, 2.25, 4.5):
        for sign in (-1, 1):
            assert isclose(count(length, sign, 0), length / 4)
        plus, minus = (count(length, sign, 1) for sign in (1, -1))
        assert isclose(plus / (plus + minus), 5 / 6)


def test_flat_sharp_bound():
    a, b, y, d = sp.symbols("a b y d", positive=True)
    r = a + y
    # Flat reverse and target caps directly from dot products, d = length.
    w = 4 * sp.pi * r**2 * (1 - (r**2 + d**2 - a**2) / (2 * r * d)) / 2
    h = (1 - (r**2 + (a + b) ** 2 - b**2) / (2 * r * (a + b))) / 2
    ratio = sp.integrate(sp.cancel(w * h), (y, 0, d)) / sp.integrate(w, (y, 0, d))
    bound = (
        d * (20 * a * b - 5 * (a + b) * d + d**2) / (120 * (a + b) * (a**2 - d**2 / 12))
    )
    assert sp.cancel(ratio - bound) == 0
    assert 0.0079 < float(bound.subs({a: 1, b: 1, d: sp.Rational(1, 10)})) < 0.008


def test_spherical_endpoints_from_unit_sphere_dots():
    # L=1. On S^3 the endpoint unit vector has dot product at least
    # cos(b) with the target centre. The tangent direction cosine is uniform.
    a, b = 0.38, 0.25
    length = 0.05 * sin(a)
    assert length < min(a, b) and a + b + length < pi / 2

    def cap(r, d, radius):
        cutoff = (cos(radius) - cos(r) * cos(d)) / (sin(r) * sin(d))
        return max(0, min(1, (1 - cutoff) / 2))

    def w(y):
        return 4 * pi * sin(a + y) ** 2 * cap(a + y, length, a)

    def fraction(gap):
        return (
            quad(lambda y: w(y) * cap(a + y, a + b + gap, b), 0, length)[0]
            / quad(w, 0, length)[0]
        )

    for j in range(1, 10):
        y = length * j / 10
        half = (length - y) / 2
        assert isclose(
            w(y), 4 * pi * sin(a + y) * sin(half) * sin(a - half) / sin(length)
        )
        h = sin(y / 2) * sin(b - y / 2) / (sin(a + y) * sin(a + b))
        assert isclose(cap(a + y, a + b, b), h)
    assert fraction(length) == 0 < fraction(length / 2) < fraction(0) < 0.025
