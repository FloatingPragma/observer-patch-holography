"""Calibration, polar, and displaced controls for the centre-reference comparison."""

import numpy as np
import sympy as sy

from ..coincidence import reader
from . import curvature as c


def test_two_independent_admissions():
    gain = 7 / 128
    for f, (n, b) in zip(c.panel.settings(), c.instruments(), strict=True):
        v = np.array(b, dtype=float).ravel()
        for y in reader.APERTURES:
            contrast = -((v @ y) ** 2) * gain**2 / 1008
            old = contrast + (v @ v) * gain**2 / 6048
            p = reader.source(f, "sharp", y, gain, central=True)
            assert abs(p - 0.5 - contrast) < 1e-14
            assert abs(reader.source(f, "sharp", y, gain) - 0.5 - old) < 1e-14
            assert reader.source(f, "shuffle", y, gain, central=True) == 0.5
            mixed = reader.source(f, "independent", y, gain, central=True)
            w = np.array(n[1:, :], dtype=float).ravel()
            assert abs(mixed - 0.5 + (w @ y) ** 2 * gain**2 / 1008) < 1e-14


def test_ten_withheld_and_shared_plane():
    v = c.common()
    assert v[:3] == [1, sy.Rational(289, 100), sy.Rational(16, 25)]
    assert v[-1] == sy.Rational(1681, 1225)


def test_displaced_event():
    gap, residual = c.displaced()
    assert gap == 6 * c.E**2 * c.z**2 / 1225
    assert residual == 51 * c.E**2 * c.z**2 / 17500


def test_equal_volume():
    a, h = sy.symbols("a h")
    delta = c.shell()
    assert sy.expand(delta - 2 * a * (375 * h - 131 * a**2) / 7875) == 0
    signed = delta.subs({a: c.IDEAL * c.DRIVE / 14, h: (c.DRIVE / 14) ** 2})
    assert signed > 0
