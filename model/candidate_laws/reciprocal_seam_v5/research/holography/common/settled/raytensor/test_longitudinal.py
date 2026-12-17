"""Distinguish sign calibration changes at exactly the same shutter frequencies."""

import json
from math import exp, pi, sqrt

from . import longitudinal as p


def test_longitudinal_receipt():
    saved = json.loads((p.HERE / "longitudinal.json").read_text())
    p.experiment.replay(p.run(), saved)
    for row in saved["rows"]:
        for obs, flip, minus in zip(
            row["plus"], row["flipped"], row["minus"], strict=True
        ):
            assert sum(obs) == sum(flip) == sum(minus) == p.N
            assert obs[2] == flip[2] and obs[0] > flip[0]
        assert all(31.99 < a <= 32.000001 for a in row["mean_offers_per_exit"])
    assert 2 * 6 * 3 * 4 * exp(-p.X) < 4e-11


def test_nominal_range_and_sign_control():
    saved = json.loads((p.HERE / "longitudinal.json").read_text())
    a, b = saved["nominal"]
    ll, _, hi = saved["control"]
    low, _, high = saved["estimate"]
    assert ll < b < hi < low < a < high < 0

    def forecast(alpha):
        return sqrt(1 - p.R**2) * (1 - 2 * p.R**2 + 4 * (alpha - 1) * p.R**2) / 42

    assert low < forecast(1) < high
    assert forecast(0) < forecast(1 / (3 * pi)) < ll
    assert forecast(28 / (3 * pi)) > 0
