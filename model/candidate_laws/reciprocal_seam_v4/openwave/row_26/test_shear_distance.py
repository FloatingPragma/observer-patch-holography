"""Independent moments of the angular projectors and signed timing controls."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import shear_distance as sd


def test_replay():
    saved = json.loads(sd.OUT.read_bytes())
    for old, row in zip(saved["trials"], sd.report()["trials"], strict=True):
        for key in row:
            np.testing.assert_allclose(old[key], row[key], atol=2e-12, rtol=0)
        for name, target in (
            ("vertex", [8 / 15, 1 / 5, 1 / 3]),
            ("face", [14 / 27, 7 / 27, 1 / 3]),
        ):
            ref, base, moved, y = np.asarray(row[name])
            np.testing.assert_allclose(ref, row["scalar_calibration"] / 5, atol=1e-12)
            np.testing.assert_allclose(y, target, atol=1e-12, rtol=0)
            np.testing.assert_allclose(moved - base, ref * sd.D**2 * y / 2, atol=1e-12)


def test_uniform_and_rotated():
    # Exact axial weights of the unit-norm transverse traceless projector.
    def moments(m6):
        plus = (F(1, 3) + F(6, 5) + m6) / 8
        inclined = (F(1, 3) - m6) / 2
        return [x * F(5, 2) for x in (plus, inclined)]

    assert moments(F(1, 7)) == [F(11, 21), F(5, 21)]
    assert (5 * F(13, 75) + 9 * F(17, 135)) / 14 == F(1, 7)
    # Direct full tensor quadrature with no azimuthal averaging shortcut.
    u, w = np.polynomial.legendre.leggauss(5)
    a = np.arange(11) * 2 * np.pi / 11
    x, y = (np.sqrt(1 - u**2)[:, None] * f(a) for f in (np.cos, np.sin))
    plus = 1 - x * x - y * y + (x * x - y * y) ** 2 / 4
    tilt = 1 - x * x - u[:, None] ** 2 + x * x * u[:, None] ** 2
    for p, expected in zip([plus, tilt], moments(F(1, 7)), strict=True):
        weights = w * p.mean(axis=1)
        assert abs(weights @ u**2 / weights.sum() - float(expected)) < 1e-13


def test_contact_control_and_error():
    t, taps, k = sd.timing(32)
    for u in np.linspace(-sd.D, sd.D, 21):
        diff = taps @ (sd.receiver(t + u, 4) - sd.receiver(t, 4))
        assert abs(diff - k * u**2 / 2) < 1e-14
    t, frozen, _ = sd.timing(32, rate=0)
    assert not frozen.any()
    with pytest.raises(ValueError, match="silent"):
        sd.panel(t, frozen, np.ones(3))
    assert (2 * 0.005 + 0.005) / 0.995 < 0.016 < (1 / 3 - 7 / 27) / 2
