"""Regression controls for the five fixed apertures."""

import json
from fractions import Fraction as F
from math import asin, cos, isclose, log2, pi, sqrt

from . import incidence as m


def test_receipt_and_controls():
    out = m.run()
    assert out == json.loads((m.HERE / "receipt.json").read_text())
    assert (
        min(
            float(F(z["haar_lower"]) / F(z["frozen_mass"]))
            for z in out["masks"].values()
        )
        > 1.77
    )
    data = json.loads((m.HERE.parent / "screen.json").read_text())
    for game in ("ray", "mixture", "shuffle"):
        hits = [abs(val) > width for _, val, width in data[game]["per_million"][5:]]
        assert sum(hits) == {"ray": 5, "mixture": 4, "shuffle": 0}[game]


def test_absolute_area_from_disclosures_fails():
    out = m.run()
    d = out["disclosed"]
    for r0, displacement, prob in zip(m.R, [0, 0, *m.OFFSETS[1:]], d, strict=True):
        r = float(r0)
        sc = 1 if r0 == m.R[0] and prob == d[0] else cos(displacement) / sqrt(2)
        exact = (2 * sc / (pi * r)) * (
            asin(r) - r * sqrt(1 - r * r) * (1 + 2 * r * r / 3)
        )
        assert abs(prob - exact) < 2e-12
        assert prob < r * r / 180
    assert isclose(d[1] / d[0], 1 / sqrt(2), abs_tol=1e-9)
    assert d[1] != d[0]


def test_exterior_sector_choices():
    # Equal B,D odds, fixed positive integer dimensions. Even permitting
    # different B and D counts cannot give one edge bit and stationarity.
    for b in range(1, 20):
        for d in range(1, 20):
            for e in range(1, 40):
                if e * e == 4 * b * d:
                    bits = (log2(b) + log2(d) + 2 * log2(e)) / 4
                    assert e % 2 == 0
                    assert isclose(bits, 0.5 + log2(e // 2))
                    assert bits != 1
    assert log2(4) / 2 == 1 and 1 - log2(4) == -1


def test_independent_circle_control():
    # Every signed centred quadratic has zero stationary mean.
    rows = json.loads((m.HERE.parent / "screen_sites.json").read_text())
    for i in range(3):
        for j in range(3):
            assert abs(sum(r[3] * ((i == j) / 6 - r[i] * r[j]) for r in rows)) < 1e-13
    # Apertures 2 and 4 partly overlap.
    assert asin(m.R[4]) - asin(m.R[2]) < 0.06 < asin(m.R[4]) + asin(m.R[2])


def test_small_ball_tube_inversion():
    # Substitute u = sqrt(d²-cos² r) sin(theta) on each half of the arc.
    # Check the Jacobian away from the integrable endpoint singularities.
    from math import sin

    for d in (0.91, 0.95, 1):
        c = 0.9
        s = sqrt(d * d - c * c)
        for j in range(-12, 13):
            theta = j * pi / 26
            u = s * sin(theta)
            projection = sqrt(d * d - u * u)
            jacobian = s * cos(theta) / projection
            kernel = projection / sqrt(projection * projection - c * c)
            assert isclose(jacobian * kernel, 1, abs_tol=1e-10)
