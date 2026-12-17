"""Can anonymous readings determine launch conditions and both permutations?"""

from itertools import permutations

import numpy as np
import pytest

from . import rail_match as m
from .rail_motion import read
from .registration import HERE, digest


def test_receipt_and_independent_keys():
    stored = read("rail_match")
    assert stored == m.make()
    for f, h in stored["inputs"].items():
        assert digest(HERE / f) == h
    again = m.make(seed=m.SEED + 1)
    for key, old in stored["panels"].items():
        new = again["panels"][key]
        a, b = (d["reserved"] for d in (old, new))
        assert a["home_key"] != b["home_key"] and a["stop_key"] != b["stop_key"]
        for row in old, new:
            geom = row["geometry"]
            assert geom["third_singular_lower"] > 0.009
            assert geom["minimum_speed"] > 0.23
        np.testing.assert_allclose(
            old["geometry"]["means"], new["geometry"]["means"], atol=1e-10
        )
    for k, v in again["comparisons"].items():
        assert v["homes"]["nearest_alternative"] > 0.0204
        assert v["stops"]["nearest_alternative"] > 0.0185
        if k in ["P_outward_Q_classes", "P_classes_Q_outward"]:
            assert v["geometry"]["smallest_resolved"] > 0.159
        else:
            assert not v["geometry"]["changed_ranges"]


def test_sorted_bottleneck_with_duplicates():
    z = np.array([1, 3, 3, 7, 10])
    y = np.array([5, 8, 1, 0, 3])
    assert max(abs(np.sort(z) - np.sort(y))) == min(
        max(abs(z - p)) for p in permutations(y)
    )


def test_duplicate_profiles_and_missing_partner():
    p = np.eye(11)
    d = {"weights": p, "error": np.zeros(11)}
    with pytest.raises(ValueError, match="ambiguous partner"):
        m.match(d, d)
    with pytest.raises(ValueError, match="Missing"):
        m.unique(np.ones((4, 4)), 0.1)


def test_all_clock_schedules_and_bad_references():
    bank = m.calendars()
    assert len(bank) == 51918
    assert {(int(a[0]), int(a[-1])) for a in bank} == {
        (i, j) for i in range(1024) for j in range(i + 1, 1024) if (j - i) % 10 == 0
    }
    flat = {"weights": np.full((11, 11), 1 / 11), "error": np.zeros(11)}
    for ref in (np.zeros(1024), np.full(1024, 1 / 11)):
        with pytest.raises(ValueError, match="unique reference"):
            m.date(flat, ref, 0, bank)


def test_direct_terminal_frequencies_after_opening_keys():
    # Different simulated counts from those forming the reference or surface estimates.
    d = read("rail_match")
    b = read("rail_blind")
    for code, row in d["panels"].items():
        obs = np.array(b["panels"][code[0]]["held"]) / b["shots"]
        idx = np.argsort(row["reserved"]["home_key"])
        chart = row["geometry"]
        residual = obs @ np.array(chart["sites"])[idx] - chart["means"]
        assert np.linalg.norm(residual, axis=1).max() < chart["mean_radius"]
