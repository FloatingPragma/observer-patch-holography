"""Check the four-word ledger, continuous controls and a clock alias."""

import json
from fractions import Fraction as F
from math import asin, exp, pi, sqrt

import numpy as np
import pytest
from numpy.polynomial.hermite import hermgauss

from ...dynamics import RATE, Sector
from . import q_neutral_action as qa


def test_receipt_and_held_BK():
    data = qa.report()
    assert json.loads(qa.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    assert data["manifest"] == (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    words = list(data["words"].values())
    assert [w["entry_mean"] * 9 for w in words] == [4, 4, 0, 0]
    assert [w["BK_without_hand"] * 81 for w in words] == [18, -60, -64, -142]
    phase = words[0]["fringe_phase_minus_pi_over_two"]
    inferred = F(9, 8) * phase
    assert inferred == qa.SLOPE
    held = data["held_changes_all_words"]
    for name, k, c in (
        ("factorized", 0, 1),
        ("full_price", inferred, 1),
        ("exchange_only", inferred, 0),
        ("reverse_full", -inferred, 1),
    ):
        assert held[name]["mean_change"] == -6 * c * k
        assert held[name]["variance_change"] == 36 * k**2
        assert held[name]["centred_excess"] == 6 * (1 + c**2) * k**2


def test_signed_rotation_and_continuous_input():
    # Fresh entry preparations, no extra visit on the final fractional link.
    a, b = qa.HAND
    pair = Sector([(a, b)], {a: 4, b: 0}, [0])
    assert pair.fluxes == ((0,), (0,))
    assert pair.words == ((4, 0), (0, 4))
    assert RATE == pi / 4
    entry = np.column_stack([pair.evolve(k) for k in range(4)])
    nodes, weights = hermgauss(32)
    k = float(qa.SLOPE)
    for var in (6, 10, 9 * sqrt(3)):
        for mu in (0, 4 / 9):
            x = mu + sqrt(2 * var) * nodes
            for scalar, extra in ((1, 0), (0, 0), (1, pi)):
                angle = RATE + extra + k * x
                common = np.exp(-1j * (RATE + extra + scalar * k * x))
                out = common[:, None] * (
                    np.cos(angle[:, None]) * entry[1]
                    + 1j * np.sin(angle[:, None]) * entry[0]
                )
                p = (weights @ (abs(out) ** 2)) / sqrt(pi)
                assert p[0] + p[2] == pytest.approx(1, abs=2e-14, rel=0)
                z = p[2] - p[0] + 1j * (p[1] - p[3])
                forecast = np.exp(2j * (RATE + k * mu)) * exp(-2 * var * k**2)
                assert z == pytest.approx(forecast, abs=2e-14, rel=0)


def test_cost_and_fluctuation_bounds():
    # The c5 covariance dominates 27D. Check the polynomial certificate
    # x−x²(1−x/4) = x(1−x/2)², including the static mode.
    for x in (F(n, 30) for n in range(41)):
        assert x - x**2 * (1 - x / 4) == x * (1 - x / 2) ** 2 >= 0
    lo, hi = qa.visibility(qa.SLOPE)
    assert 0.88533 < lo < hi < 0.95421
    assert 3.76575 < qa.cost_floor() < 3.76576
    dz = 2 * lo * np.sin(1 / 36)
    assert 0.00910 < qa.cost_floor() * dz**2 < 3 / 128
    assert 9 / 4 * asin(2 * sqrt(2) * 0.0005 / 0.885) < 0.00360
    assert sqrt(9 / 64 + 0.02) / 6 < 0.067


def test_integer_blind_control():
    # The two exchange sectors have the native relative phase at every
    # integral entry. The second field moment separates the continuous test.
    for x in range(-5, 6):
        assert np.exp(-2j * (RATE + pi * x)) == pytest.approx(-1j, abs=1e-14, rel=0)
    assert qa.visibility(pi)[1] < 1e-50
    assert 36 * pi**2 > 355
