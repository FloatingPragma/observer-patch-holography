"""Synthetic geodesic chords. The sampler sees three lengths, no angles."""

from math import asin, asinh, sin, sinh, sqrt

import pytest


def chord(k, a, b, cosine):
    """Exact distance in a space of constant curvature k via half angles."""
    if not k:
        return sqrt(a * a + b * b - 2 * a * b * cosine)
    w = sqrt(abs(k))
    f, inv = (sin, asin) if k > 0 else (sinh, asinh)
    h = f(w * (a - b) / 2) ** 2 + f(w * a) * f(w * b) * (1 - cosine) / 2
    return 2 * inv(sqrt(h)) / w


def score(blank, a, b, d):
    if not blank:
        return (a * a + b * b - d * d) / (2 * a * b)
    return (sin(a) * sin(b) + 2 * (sin((a - b) / 2) ** 2 - sin(d / 2) ** 2)) / (
        sin(a) * sin(b)
    )


def survey(t, radius, blank, slope, *, paired=True, lengths=True, opposite=True):
    total = denominator = 0
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        for sign in (1, -1) if paired else (1,):
            a = radius * (1 + (i + 1) * t / 8)
            b = radius * (1 + sign * (j + 1) * t / 9)
            cosine = sign * sin(t * (i + j + 1) / 10)
            if not opposite and sign < 0:
                cosine += t / 8
            d = chord(blank + slope * t, a, b, cosine)
            if not lengths:
                a = b = radius
            total += score(blank, a, b, d)
            denominator += a * b
    return 18 * total / denominator


def change(radius, blank, slope, **kw):
    h = 0.001
    return (
        survey(h, radius, blank, slope, **kw) - survey(-h, radius, blank, slope, **kw)
    ) / (2 * h)


@pytest.mark.parametrize("blank", [0, 1])
def test_signs_and_motion(blank):
    for gain in (-0.087, 1.704466666666667):
        coarse = change(0.08, blank, gain / 3)
        fine = change(0.04, blank, gain / 3)
        assert abs(fine - gain) < 0.001
        assert abs((4 * fine - coarse) / 3 - gain) < 0.00001
    # Fixed curvature, moving stations and angles. Each shortcut fails.
    assert abs(change(0.04, blank, 0)) < 1e-7
    for shortcut in ("paired", "lengths", "opposite"):
        assert abs(change(0.04, blank, 0, **{shortcut: False})) > 500
