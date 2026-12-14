"""Rational local network, held clock and a control for the radial assumption."""

from fractions import Fraction as F
import json
from math import sqrt

import numpy as np
import pytest

from . import harmonic_probe as t
from ...runner import check

REC = json.loads(t.OUT.read_bytes())


def test_replay():
    check(t.run(), REC)
    assert REC["proper_length"] is REC["lapse_ratio"] is None


@pytest.mark.parametrize("name, w", [("registered", F(1)), ("changed", F(1, 4))])
def test_ring_and_reciprocal_flights(name, w):
    # Exact ring Dirichlet block in order 7,39,41,47.
    row = REC[name]
    L = np.array([[20, 0, -1, -2], [0, 6, -1, -1], [-1, -1, 6, 0], [-2, -1, 0, 10]])
    a = np.array([2, 1, 1, 2])
    middle = np.array(REC["probe_numerators"][1:])
    assert np.min(np.diag(L) - np.abs(L - np.diag(np.diag(L))).sum(axis=1)) > 0
    np.testing.assert_array_equal(L @ middle, 607 * a)
    K = F(int(6 * 607 - a @ middle), 3 * 607)
    assert K == F(960, 607)
    assert abs(row["capacity"] - float(K)) < 1e-12
    assert abs(row["radar"]["first_moment"] - 3531 / 607) < 1e-12
    assert row["conditional_min_radial_duration_squared"] == 2 * 3531 / 960
    assert row["max_duration_if_optical_echo"] == 2
    tail = [(3 - w) * F(83, 1821), (w * 83 + 153) / 1821]
    expected = [-float(K), 0, 0, 0, 0, *map(float, tail)]
    np.testing.assert_allclose(row["probe_response"], expected, rtol=0, atol=1e-12)
    # Both direct paths use one intermediate area. First mirror return
    # is the product of the forward and reverse amplitudes.
    flights = [2 * (3 - w) / 189, (2 * w / 7 + 1) / 27]
    echoes = [[0, 0, 0, float(x * x)] for x in flights]
    np.testing.assert_allclose(row["radar"]["two_echoes"], echoes, rtol=0, atol=1e-12)
    assert min(flights) ** 2 > F(4, 10000)
    # Independently propagate each displacement to count 2 on the five
    # readers. Check the actual square rather than the predicted difference.
    assert row["radar"]["kinetic_weights"] == [21, 3, 3, 6]
    for i, y in enumerate([1, -1]):
        # p(2) = p(0) - L p(0)/9 since all driven areas are one.
        # L times the initial dipoles at 40,7,39,41,47 respectively.
        lap = [7, -1 - (3 - 2 * w) * y, 0, -7, -2 + y]
        signal = F(467, 607) - sum(
            x * q for x, q in zip(lap, REC["probe_numerators"], strict=True)
        ) / F(9 * 607)
        assert abs(float(signal**2) - row["same_then_opposite_excess"][2][i]) < 1e-12
    diff = row["same_minus_opposite_at_two"]
    assert diff < -0.0124 if w == 1 else diff > 0.0096


@pytest.mark.parametrize("name", ["registered", "changed"])
def test_optical_gain_and_omission(name):
    limits = REC[name]["conditional_calibration"]
    gain = F(str(limits["kinetic_to_capacity_gain_max"]))
    fraction = F(str(limits["extra_capacity_over_measured_min"]))
    extra = F(str(limits["extra_capacity_min"]))
    # Exact chart values at the error corner most favourable to a short trip.
    moment = F(3531, 607) - F(7, 10000)
    K = F(960, 607) + F(1, 10**6)
    assert 2 * K / moment <= gain < F(5439, 10000)
    assert F(8388, 10000) < fraction <= (moment / 2 - K) / K
    assert F(13266, 10000) < extra <= moment / 2 - K
    # Positive omitted kinetic moment at fixed profile widens the capacity deficit.
    # At d=2 a constant S saturates the two-moment bound alone.
    for omitted in (F(0), F(1, 3)):
        needed = (moment + omitted) / 2
        assert needed - K >= extra + omitted / 2
        assert 2 * (moment + omitted) / K > 4
        S = 2 * needed
        assert S / 2 == needed and S == moment + omitted
        assert 2 * (moment + omitted) / needed == 4


def test_resolution_and_relaxed_geometry():
    eps = F(1, 10**6)
    # Ratio from a decoded flux over a decoded seam reading.
    assert 22 * eps / (F(2, 63) - eps) < F(7, 10000)
    assert sum(t.PROFILE[1:]) < 607
    mass_moment, K = F(3531, 607), F(960, 607)
    assert 2 * (mass_moment - F(7, 10000)) / (K + eps) > F(271, 100) ** 2
    assert (K + eps) * 4 / (2 * (mass_moment - F(7, 10000))) < F(545, 1000)
    assert 4 * (F(26, 100) * 2 * eps / 3 + (2 * eps / 3) ** 2) < eps
    # Keep capacity, integrated inertia and first moment fixed. Drop
    # monotonicity of the positive cross section. u is the harmonic level.
    mean2 = 33 / K
    width, low = F(12, 100), F(1, 10)
    extra = (mean2 - low**2) / width
    centre = (mass_moment / K - low**2 / 2) / (width * extra)
    assert width / 2 < centre < 1 - width / 2
    assert low**2 + width * extra == mean2
    assert low**2 / 2 + width * centre * extra == mass_moment / K
    distance = low * (1 - width) + width * sqrt(low**2 + extra)
    assert 3 < 2 * distance < 4
