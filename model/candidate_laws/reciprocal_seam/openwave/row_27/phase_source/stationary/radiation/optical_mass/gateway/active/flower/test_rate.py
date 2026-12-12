"""Bound the independent draw before taking any range limits."""

from itertools import combinations
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower import (
    rate,
)


def test_readings():
    q = json.loads((rate.HERE / "readings.json").read_text())
    bounds = rate.envelopes(q)
    assert bounds["both"].shape == (8, 2)
    assert bounds["double"][:, 1].max() < 0
    assert (bounds["double"][:, 0] - bounds["both"][:, 1]).min() > 4.7e-5


def test_arbitrary_feedback():
    # Exhaust all schedules for a finite, nonlinear response to repeated bookings.
    t, p = 8, 0.003
    rng = np.random.default_rng(26)
    a = rng.uniform(-2, 2, size=t)
    total = 0.0
    for n in range(1, t + 1):
        for hits in combinations(range(t), n):
            d = a[hits[0]] if n == 1 else rng.uniform(-2, 2)
            total += d * p**n * (1 - p) ** (t - n)
    assert abs(total / p - a.sum()) <= (t - 1) * p * abs(a.sum()) + t * (t - 1) * p
