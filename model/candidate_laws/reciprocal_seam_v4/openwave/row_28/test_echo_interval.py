"""Check exact bins and the one-clock decision against the two clock maps."""

from fractions import Fraction as F
import json
from math import exp, log

import pytest

from . import echo_interval as m


def test_exact_decision_and_bin_ambiguity():
    data = json.loads(m.OUT.read_bytes())
    calc = m.report()
    for key, bins in (
        ("bounded", [4, 8, 30]),
        ("nominal_expansion", [4, 8, 15]),
        ("late_interval", [4, 8, 15]),
    ):
        saved, case = data[key], calc[key]
        assert saved["bins"] == case["bins"] == bins
        for field in ("initial_odds", "displacement", "step_factor", "factors"):
            assert saved[field] == case[field]
        for field in ("delays", "pair_rates"):
            assert saved[field] == pytest.approx(case[field], abs=1e-12, rel=0)
        for f, n in zip(case["factors"], bins, strict=True):
            r = case["step_factor"]
            assert r ** (n - 1) < F(f) ** 64 <= r**n

    r = F(63, 64)
    hi = r**62 * (1 - r**8) / (1 - r**3)
    lo = r**66 * (1 - r**29) / (1 - r**8)
    assert hi < F(967, 1000) and lo > F(1095, 1000)
    assert float(hi) == data["max_first_ratio"]
    assert float(lo) == data["min_second_ratio"]


def test_clock_maps_and_fitted_rates():
    data = m.report()
    for key in ("bounded", "nominal_expansion", "late_interval"):
        row = data[key]
        z = row["initial_odds"]
        h = log(row["step_factor"]) / 64

        def optical(t):
            if z is None:
                return -exp(-h * t)
            return 1 / (1 + exp(-h * t) / float(F(z)))

        for j, q in enumerate(row["delays"]):
            diff = optical(64 * j + q) - optical(64 * j)
            assert abs(diff - float(F(row["displacement"]))) < 1e-14
        a, b = row["pair_rates"]
        if z is None:
            assert abs(a - h) + abs(b - h) < 1e-14
        else:
            assert 0 < a < b < h
        # A calibration using only the first two returns always fits them.
        x, y, w = row["delays"]
        assert abs(m.invariant_ratio(a, x, y, 64) - 1) < 1e-14
        if z is not None:
            assert m.invariant_ratio(a, y, w, 64) > 1

    with pytest.raises(ValueError, match="increasing"):
        m.fitted_rate(4, 4)
    for start in (None, F(1)):
        with pytest.raises(ValueError, match="complete"):
            m.ratios(start, F(1, 4), 2)
