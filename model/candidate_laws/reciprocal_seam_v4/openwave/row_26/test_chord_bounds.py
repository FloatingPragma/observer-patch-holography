"""Independent spherical chords and finite timing errors."""

from fractions import Fraction as F
from itertools import product
import json
from math import asin, hypot, sin

import pytest

from . import chord_bounds as c


def test_radial_mismatch():
    # Different endpoint radii and an oblique Euclidean direct path.
    a, b = 0.99, 1.01
    half_sine = sin(0.05)
    actual = hypot(a - b, 2 * (a * b) ** 0.5 * half_sine)
    matched = (a + b) * half_sine
    for x, y, z in product((-0.002, 0.002), (-0.001, 0.001), (-0.003, 0.003)):
        t = a + b + actual + z
        lo, hi = c.chord(t, (2 * a + x, 2 * b + y), abs(z), (abs(x), abs(y)))
        assert lo < matched < hi
    with pytest.raises(ValueError):
        c.chord(1, (2, 2), 0, (0, 0))


def test_spherical_arcs_and_all_errors():
    receipt = json.loads(c.OUT.read_text())
    assert c.receipt() == receipt
    assert [x["separated"] for x in receipt["tests"]] == [False, True, False]
    e = c.EPS
    for theta in c.ANGLES:
        table = c.controls(theta)
        a = sin(float(theta) / 2)
        for name, radius, distance in [
            ("flat", 1, 2 * a),
            ("round", 100 * sin(0.01), 200 * asin(sin(0.01) * a)),
        ]:
            low, high = table[name + "_radius"]
            t0, t1 = table[name + "_chord"]
            assert float(t0) - 1e-16 <= distance <= float(t1) + 1e-16
            assert low < radius < high
            for x, y, z, w, v in product((-e, e), repeat=5):
                times = c.chord(2 + t0 + x, (2 + y, 2 + z), e, (e, e))
                angle, lapse = theta + w, 1 + v
                r, s = c.radius(
                    times, (angle - e, angle + e), (lapse - e, lapse + e), 1
                )
                assert low <= r <= radius <= s <= high


def test_lapse_control_and_large_angles():
    # Both lapse choices keep the same optical geometry and optical distances.
    theta = F(1, 250)
    times = c.controls(theta)["flat_chord"]
    r0 = c.radius(times, (theta, theta), (1, 1), 1)
    q = F(101, 100)
    r1 = c.radius(times, (theta, theta), (q, q), 1)
    assert r0[0] <= 1 <= r0[1] < r1[0] <= q <= r1[1]
    assert c.radius((F(1), F(1)), (F(1), F(1)), (1, 1), 0) == (1, 1)
    # Radius one, K=2 and a cone tip on a shortest path, Kθ>π.
    lo, hi = c.radius((F(1), F(1)), (F(2), F(2)), (1, 1), 2)
    assert lo <= 1 <= hi
    with pytest.raises(ValueError):
        c.radius(times, (0, theta), (1, 1), 1)
