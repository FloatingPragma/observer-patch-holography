"""Unlabelled mixtures, pooled-rate ambiguity and a class-specific entropy response."""

from math import fsum, log

import pytest

from . import detector as d
from .frames import read


def calibration():
    receipt = read("world/detector.json")
    return {int(k): v for k, v in receipt["J1_J0_rates"].items()}


def test_single_setting_fails():
    calib = calibration()
    # The same frequency in two unlabelled cohorts does not determine
    # either the mixing fraction or the entropy tangent without side data.
    p0, s0 = d.estimate((3, 0, 0, 0), 0.25, calib)
    p1, _ = d.estimate((3, 0, 0, 4), 0.25, calib)
    assert abs(p0 - p1) > 0.01
    p2, s2 = d.estimate((3, 4, 3, 0), 0.25, calib)
    assert p2 == p0 and s2 / s0 == pytest.approx(log(2) / log(4 / 3))
    with pytest.raises(ValueError, match="No matched"):
        d.estimate((0, 0, 0, 0), 0.25, calib)
    with pytest.raises(ValueError, match="No matched"):
        d.estimate((3, 4, 3, 4), 0.25, calib)
    with pytest.raises(ValueError, match="Outside"):
        d.estimate((3, 0, 0, 0), 0.5, calib)


def test_all_words():
    data = d.report()
    assert data == read("world/detector.json")
    assert data["pure_words_J0_J1"] == [334, 98]
    assert data["matched"] == 98 and data["other_matched"] == 96
    assert data["max_J1"] + 0.086 < 0.2261 < data["min_J0"] - 0.086
    assert data["unpaired_guard_zero"] == 224
    assert [row[-1] for row in data["E10_zero_count_negative_slope_pairs"]] == [
        21,
        35,
        14,
        20,
        8,
    ]


def test_target_hidden_from_mixed_cohorts():
    weights, readings = d.census()
    cal = calibration()
    assert sum(weights.values()) == 16384
    # Feed just two non-target readings and a binary event to the receiver.
    estimates = {}
    for f, (_, p, _) in readings.items():
        yes, no = (d.score(f[4], f[10], ans, cal) for ans in (1, 0))
        estimates[f] = p * yes + (1 - p) * no
        if f[4] == 3:
            assert yes < 0 and no > 1
        assert abs(estimates[f] - (f[11] == -3)) < 1e-10
    mean = fsum(weights[f] * q for f, q in estimates.items()) / 16384
    assert abs(mean - 3 / 32) < 1e-11


def test_local_tangent():
    calib = calibration()
    for record, z in (((3, 0, 0, 0), 3), ((3, 0, 0, 4), 2), ((3, 4, 0, 4), 1)):
        lo, hi = calib[record[-1]]
        p = z / (2 * z + 1)
        m = p * lo + (1 - p) * hi
        u, slope = d.estimate(record, m, calib)

        def entropy(r, hi=hi, lo=lo):
            q = (hi - r) / (hi - lo)
            return -q * log(q) - (1 - q) * log(1 - q)

        step = 1e-6
        assert abs(u - p) < 1e-12
        assert abs((entropy(m + step) - entropy(m - step)) / (2 * step) - slope) < 1e-8
