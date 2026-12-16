"""Check the stored four-rate experiment, branch choice and power bounds."""

import json
from math import acos, cos, pi, sin, sqrt

import numpy as np
import pytest

from . import moment_test as mt


def test_replay_and_held_exposure():
    saved = json.loads(mt.OUT.read_text())
    run = mt.report()
    for key in (
        "unexposed_counts_1_2",
        "speed_fit",
        "surveyed_angle",
        "exposed_minus_plus_counts_1_2",
        "ratio",
        "no_polarization_ratio",
    ):
        np.testing.assert_allclose(run[key], saved[key], rtol=0, atol=1e-11)
    assert tuple(saved["codata_2022_abs_g_e_and_uncertainty"]) == mt.G_E
    a, v = pi / 8, pi / 4
    assert saved["speed_fit"][0] < v < saved["speed_fit"][1]
    assert saved["surveyed_angle"] == pytest.approx(a, abs=1e-12)
    for sign, pair in zip((-1, 1), saved["exposed_minus_plus_counts_1_2"], strict=True):
        k = (2 - cos(a)) ** 2 + (1 - sign * sin(a)) ** 2
        w = sqrt(1 / 24**2 + v**2 * k)
        assert 0 < w < pi / 2
        assert pair == pytest.approx(
            [v**2 * k * (sin(t * w) / w) ** 2 for t in (1, 2)], abs=1e-11
        )
    assert saved["ratio"][0] < 2 < saved["ratio"][1] < mt.G_E[0] - mt.G_E[1]
    assert max(map(abs, saved["no_polarization_ratio"])) < 1e-8


def test_raw_counts_and_resolution():
    data = json.loads(mt.OUT.read_text())
    negative, positive = data["exposed_minus_plus_counts_1_2"]
    lo, hi = data["speed_fit"]
    a = data["surveyed_angle"]

    def bound(first, second, err, v):
        def w(row, e):
            return acos(sqrt((row[1] - e) / (4 * (row[0] + e))))

        return (w(first, err) ** 2 - w(second, -err) ** 2) / (2 * sin(a) * v**2)

    sample = data["simulated_fixed_calibration"]
    n = sample["trials"]
    minus, plus = np.array(sample["hits"]) / n
    assert n == 2_000_000 and sample["risk"] == 0.01
    assert sample["ratio"] == pytest.approx(
        [bound(minus, plus, -mt.radius(n), hi), bound(minus, plus, mt.radius(n), lo)],
        abs=1e-11,
    )
    assert sample["ratio"][0] < 2 < mt.G_E[0] < sample["ratio"][1]
    for key, factor in (("ideal_center", 1), ("sampling_envelope", 2)):
        upper = []
        for size in sorted(map(int, data[key])):
            err = factor * mt.radius(size)
            interval = data[key][str(size)]
            assert interval == pytest.approx(
                [
                    bound(negative, positive, -err, hi),
                    bound(negative, positive, err, lo),
                ],
                abs=1e-11,
            )
            upper.append(interval[1])
        assert upper[1] < mt.G_E[0] - mt.G_E[1] < mt.G_E[0] + mt.G_E[1] < upper[0]
