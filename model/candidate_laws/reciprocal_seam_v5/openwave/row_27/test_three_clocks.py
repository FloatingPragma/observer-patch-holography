"""Conditional clock tests. No synthetic reading is counted as a World observation."""

from fractions import Fraction as F
from itertools import product

from . import test_probe_geometry as geom


def invert(t, h, y):
    a = (-37 * t + 84 * h - 38 * y) / 9
    b = (24 * h - 14 * t - 10 * y) / 3
    d = (-t + 3 * h - 2 * y) / 9
    return a, b, d, (16 * t - 21 * h + 8 * y) / 3


def test_registered_ruler():
    geom.test_all_projections_and_alias()
    geom.test_all_probe_distances_and_equal_displacement_control()
    assert F(3, 4) != F(3, 4) / F(7, 8)


def test_uniform_and_compact_controls():
    # Unit response, two independent perturbations and a mixed case.
    for gain, mu, curvature in product(
        (F(1), F(3, 7)), (F(0), F(1, 100)), (F(0), F(1, 37), F(1, 25))
    ):
        u, t, h, y = [gain * (1 - 2 * mu / i - curvature * i * i) for i in range(1, 5)]
        assert min(u, t, h, y) > 0
        assert invert(t, h, y) == (gain, gain * mu, gain * curvature, u)
        a, b, d, held = invert(t / h, F(1), y / h)
        assert (b / a, d / a, held) == (mu, curvature, u / h)
        assert 3 * (u + F(1, 1000)) != 16 * t - 21 * h + 8 * y
        if curvature == F(1, 37):
            # Even exact H:Y timing is unchanged when compact mass is added.
            assert y / h == F(3, 4)
            assert (7 * t + 5 * y == 12 * h) == (mu == 0)


def test_precision_and_pressure_controls():
    scale = F(1, 37)
    ref = [1 - i * i * scale for i in range(1, 5)]
    signal = [x - F(1, 50 * i) for i, x in enumerate(ref, 1)]
    # A radius-dependent lapse multiplier can copy this while leaving the spatial reference intact.
    gain = [y / x for x, y in zip(ref, signal, strict=True)]
    assert gain[2] == gain[3] and gain[0] != gain[2]
    assert [x * q for x, q in zip(ref, gain, strict=True)] == signal
    error = F(1, 10000)
    estimates = [
        invert(*(x + j * error for x, j in zip(signal[1:], pattern, strict=True)))
        for pattern in product((-1, 1), repeat=3)
    ]
    for i, k in enumerate((F(159, 9), F(16), F(6, 9), F(15))):
        assert (
            max(abs(row[i] - invert(*signal[1:])[i]) for row in estimates) == k * error
        )
    assert min(row[1] for row in estimates) > 0
