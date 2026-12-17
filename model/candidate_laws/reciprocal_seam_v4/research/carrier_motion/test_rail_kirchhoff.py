"""Check the cap inverse against independent translated waves and rank controls."""

from math import cosh, sinh

import numpy as np
import pytest

from . import rail_kirchhoff as k
from .rail_motion import read


def test_cap_and_invisible_sector():
    got = k.make()
    saved = read("rail_kirchhoff")
    assert got["checks"] == 12 and got["absolute_determinant"] == pytest.approx(0.144)
    for a, b in zip(got["queries"], saved["queries"], strict=True):
        assert a["record_interval"] == b["record_interval"]
        assert a["record_interval"][-1] < a["date"]
        assert a["invisible_mode_recovered_magnitude"] == pytest.approx(
            b["invisible_mode_recovered_magnitude"]
        )
        assert (
            a["flux_error_observed"] <= a["flux_error_bound"] + a["roundoff_allowance"]
        )
    with pytest.raises(ValueError, match="missing"):
        k.fit(k.CAP[:3], k.emit(k.B, k.CAP[:3])[0])
    with pytest.raises(ValueError):
        k.bound(k.B, 0, 0, 0, 0)


def test_non_band_limited_wave_from_full_screen():
    # (cosh(r/L)-sinh(r/L) w.v)^(-1+i nu) is a continuous spectrum
    # eigenfunction. Here the full angular traces are evaluated directly.
    v = np.array([2, -3, 6]) / 7
    point = np.array([0.28, 0.4, -0.22])
    r = np.linalg.norm(point)
    time = 2.4
    nu = 3.6
    power = -1 + 1j * nu
    b = k.B / k.L

    def known(w):
        x = cosh(b) - sinh(b) * (w @ v)
        return x**power, power * x ** (power - 1) * (sinh(b) - cosh(b) * (w @ v)) / k.L

    expected = (cosh(r / k.L) - sinh(r / k.L) * (point @ v) / r) ** power * np.exp(
        -1j * nu * time / k.L
    )
    directions, weights = k.quadrature(68)
    f, g = known(directions)

    def kernel(radius):
        d = k.L * np.arccosh(
            cosh(radius / k.L) * cosh(r / k.L)
            - sinh(radius / k.L) * sinh(r / k.L) * (directions @ point) / r
        )
        return np.exp(-1j * nu * (time - d) / k.L) / (k.L * np.sinh(d / k.L))

    h = 1e-4
    slope = (
        kernel(k.B - 2 * h)
        - 8 * kernel(k.B - h)
        + 8 * kernel(k.B + h)
        - kernel(k.B + 2 * h)
    ) / (12 * h)
    got = (k.L * sinh(b)) ** 2 * weights @ (g * kernel(k.B) - f * slope)
    assert abs(got - expected) < 2e-9
    # Applying the degree-one cap assumption to this wave gives a false prediction.
    v0, v1 = known(k.CAP)
    wrong = k.recover(
        point,
        time,
        np.array([nu / k.L]),
        k.fit(k.CAP, v0[:, None]),
        k.fit(k.CAP, v1[:, None]),
    )
    assert abs(wrong[0] - expected) > 0.1
