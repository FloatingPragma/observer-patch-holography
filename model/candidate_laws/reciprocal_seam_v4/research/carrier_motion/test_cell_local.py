"""A one-site forecast. Keep later outcomes sealed until comparison."""

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from . import cell_local as local


def test_forecasts_against_independent_propagation_and_counts():
    checked = local.make()
    fresh = local.sample()
    radius = local.load("radius")
    mixes = np.vstack([np.ones(10) / 10, radius["six_recipes"]])
    truth = local.load("home")
    for i, h in enumerate([6, 0]):
        src, A, T = local.readings(h, independent=True)
        raw = truth["panels"][i]
        for key in ["calibration_words", "calibration_sites", "words", "held"]:
            assert (
                np.max(
                    abs(
                        local.frequencies(raw[key])
                        - local.frequencies(fresh["panels"][i][key])
                    )
                )
                < 2 * local.EPS
            )
        assert src["holders"][h] == raw["observer"]
        assert np.max(abs(local.frequencies(raw["calibration_words"]) - A)) < local.EPS
        assert np.max(abs(local.frequencies(raw["calibration_sites"]) - T)) < local.EPS
        panel = checked["panels"][i]
        geo = local.load("hull")["panels"][i]
        X = local.frame(geo["with_common_finite_directions"])
        P = (mixes @ T.reshape(10, -1)).reshape(7, 5, 7)
        assert panel["word_min_singular_lower"] > 0.00264
        assert panel["probability_l2_error"] < 0.000021
        assert panel["mean_l2_error"] < 0.000043
        assert panel["third_half_difference_singular_lower"] > 0.00017
        assert (
            np.max(np.linalg.norm(panel["probabilities"] - P, axis=-1))
            < panel["probability_l2_error"]
        )
        assert (
            np.max(np.linalg.norm(panel["positions"] - P @ X, axis=-1))
            < panel["mean_l2_error"]
        )
        vol = panel["volumes"]
        for q, points in zip(vol, P @ X, strict=True):
            assert abs(ConvexHull(points).volume - q["estimate"]) < q["error"]
        for j in (1, 3, 5):
            assert (
                abs(vol[j]["estimate"] - vol[j + 1]["estimate"])
                > vol[j]["error"] + vol[j + 1]["error"]
            )
        stored = local.load("local")["panels"][i]
        np.testing.assert_allclose(
            stored["positions"], panel["positions"], rtol=1e-9, atol=1e-12
        )


def test_three_binary_readings_are_insufficient():
    for h in (6, 0):
        _, A, T = local.readings(h, independent=True)
        _, B, _ = local.readings(h, independent=True, visits=local.VISITS[:3])
        np.testing.assert_allclose(A.reshape(10, 8, 2).sum(2), B, rtol=0, atol=1e-12)
        null = np.linalg.svd(B.T)[2][-2:]
        shifts = 0.09 * null
        assert (0.1 + shifts).min() > 0
        np.testing.assert_allclose(shifts.sum(1), 0, atol=1e-12)
        np.testing.assert_allclose(shifts @ B, 0, atol=1e-12)
        assert np.linalg.norm(shifts @ A) > 0.0001
        assert np.linalg.norm(shifts @ T.reshape(10, -1)) > 0.001


def test_blind_prediction_rejects_bad_comparison():
    raw = local.load("home")["panels"][0]
    geo = local.load("hull")["panels"][0]
    X = local.frame(geo["with_common_finite_directions"])
    dates = local.load("clock")["receivers"][0]["dates"]
    raw["held"][0][0] = raw["held"][0][0][::-1]
    with pytest.raises(ValueError, match="endpoint comparison failed"):
        local.compare(raw, X, dates, (1, 1))
    raw["calibration_words"][0] = raw["calibration_words"][1]
    with pytest.raises(ValueError, match="cannot resolve"):
        local.forecast(
            raw["calibration_words"], raw["calibration_sites"], raw["words"], X
        )


def test_spacetime_simplex_survives_drift_but_rejects_a_plane():
    report = local.make()
    for p in report["panels"]:
        assert 2.39e-6 < p["four_volumes"][0]["modular"][0]
        assert p["four_volumes"][0]["modular"][1] < 2.55e-6
        for j in (1, 3, 5):
            a, b = [p["four_volumes"][i]["modular"] for i in (j, j + 1)]
            assert a[1] < b[0] or b[1] < a[0]
        for x, item in zip(np.array(p["positions"]), p["four_volumes"], strict=True):
            lo, hi = item["per_return"]
            assert lo > 0
            assert lo < item["held_per_return"] < hi
            # Reverse one axis, change the origin, add a uniform drift.
            v = (
                x[:, [1, 0, 2]]
                + [0.1, 2.0, -1.4]
                + np.arange(5)[:, None] * [4.0, 2.0, 3.0]
            )
            value = local.four_volume(v, p["mean_l2_error"], [1, 1])
            np.testing.assert_allclose(value["modular"], [lo, hi], rtol=0, atol=1e-14)
            v[:, 2] = np.arange(5) * 0.5
            assert local.four_volume(v, 0.0, [1, 1])["modular"][0] == 0
