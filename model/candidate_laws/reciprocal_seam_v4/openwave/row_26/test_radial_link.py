"""Finite checks on the angular interpretation of the idle-link records."""

from fractions import Fraction as F
import json

import numpy as np

from . import idle_link as link


def bound(w):
    d = 1 / (1 + w)
    return 16 * (F(1, 2) - d**2) / (1 - d**2)


def test_wait_coefficients_and_probe_disturbance():
    data = json.loads(link.OUT.read_bytes())
    assert data["pairs"] == [[291, 290], [290, 481]]
    rates = []
    for key in ["reference", "psi"]:
        row = data["trials"][key]
        z = link.fringe(np.array(row["hits"]) / data["unit"])
        phases = np.angle(z[1] / z[0])
        np.testing.assert_allclose(phases, np.array([3, 5]) / 108, atol=2e-10, rtol=0)
        rates.append(sum(row["sharp"][2:4]) / data["unit"])
    assert min(rates) > 0.3873 and rates[0] - rates[1] > 0.0131
    # One upper and one lower phase, using the absolute margin in idle_link.
    eps = F(236, 10**6)
    w = F(3, 10) * (F(5, 108) - eps) / (F(3, 108) + eps)
    assert w > F(493, 1000) and bound(w) > F(149, 100)
    assert bound(F(1, 2)) == F(8, 5)


def test_filled_core():
    # A bounded regular flux density. Weight before the core edge is x⁴/d⁶.
    d = F(4, 5)

    def weight(n):
        return d ** (n - 1) / (n + 5) + (1 - d ** (n - 1)) / (n - 1)

    assert weight(0) == F(1, 2)
    # Integrate h+n directly, using the regular interior in equal_shells.
    inner = sum(
        v * (k * weight(k - 1) - weight(0)) / (k - 1)
        for k, v in [(3, F(35, 2)), (5, F(21)), (7, F(-45, 2))]
    )
    assert 16 - inner / weight(0) == F(2824231, 412500) > bound(weight(0))


def test_different_fixed_apertures():
    # Mass increment proportional to y^10(1-y²/b²)^2 below b. Integrate in y/b.
    b2, d = F(17, 22), F(9, 10)
    assert b2 < d**2

    def moment(k):
        return F(1, 11 + k) - F(2, 13 + k) + F(1, 15 + k)

    assert b2 * moment(2) / moment(0) == F(1, 2)
    assert [8 * (i * i - F(1, 2)) for i in (1, 2, 3)] == [4, 28, 68]
    w = 1 / d - 1
    assert w / F(2, 9) == F(1, 2)
    assert bound(w) < 0
