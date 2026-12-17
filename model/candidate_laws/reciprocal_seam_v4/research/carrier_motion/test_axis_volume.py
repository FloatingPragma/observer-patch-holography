"""Volume forecasts, calibrated rulers and checks on all held releases."""

import json
from copy import deepcopy

import numpy as np
import pytest

from . import axis_bulk as b
from . import axis_checks as checks
from . import axis_future as f
from . import axis_volume as v
from . import axis_words as w


def receipt(name):
    return json.loads((w.HERE / f"axis_{name}.json").read_bytes())


def test_material_rulers_and_loss_of_sign():
    data = receipt("tapes")
    frames = [b.ruler(data, k) for k in (0, 1)]
    b.align(frames)
    for frame in frames:
        assert frame["raw_lower"] > 0.10
        assert frame["parallelepiped"] == pytest.approx(
            np.sqrt(2 / 5 - 2 / (5 * np.sqrt(5)))
        )
        assert v.masks(frame).shape == (4, 16807)
    mute = deepcopy(data)
    mute["panels"][0]["signed_pairs"][1] = [0, data["angle_trials"], 0]
    with pytest.raises(ValueError):
        b.ruler(mute, 0)
    assert receipt("bulk")["volumes_through_writes_zero_to_five"] == pytest.approx(
        np.array([0, 0, 0, 2, 4, 5]) * frames[0]["parallelepiped"] / 6
    )


def test_prefix_and_scores():
    data = receipt("tapes")
    full = v.generate(data)
    checked = receipt("checks")
    for k, panel in enumerate(full["panels"]):
        rank = panel["prefix_and_four_readings_rank_247"]
        assert rank["total_residual_billionths"] < 27_000_000
        assert max(panel["absolute_bias_upper_trillionths"]) < 400_000
        assert max(panel["simultaneous_error_at_999_per_1000"]) < 2e-6
        filed = receipt("volume")["panels"][k]
        scale = receipt("future")["panels"][k]
        for source, obs in checked["forward"].items():
            values = [
                obs["noncoplanar"],
                obs["mean_spatial_volume"] / scale["spatial_unit"],
                obs["nonzero_simplex"],
                obs["mean_spacetime_volume"] / scale["unit"],
            ]
            est = panel["predictions"][source]
            assert np.max(abs(np.array(est["rates"]) - values)) < 1e-8
            assert np.max(abs(np.array(est["sample"]) - values)) < 2e-6
            # Read the committed weights from frequencies, with no decoder internals.
            rates = (
                np.asarray(data["panels"][k]["local_words"][source]["rate_units"])
                / data["rate_scale"]
            )
            plain = np.asarray(filed["scores_numerator"]) @ rates / full["denominator"]
            np.testing.assert_allclose(plain, values, rtol=0, atol=1e-8)


def test_same_fresh_trials_and_real_monitoring_differ():
    report = checks.check()
    for key in ("future_sha256", "bulk_sha256"):
        assert report[key] == receipt("checks")[key]
    for key, err in report["max_error"].items():
        assert err < (1e-5 if key.startswith("sampled") else 1e-9)
    assert report["uniform_event_bound_at_999_per_1000"] < 0.0025
    for trials in report["prefix_controls"]:
        for name in ("position_1_at_57", "nonzero_simplex"):
            case = trials[name]
            assert case["first_five_tv"] < 1e-12
            assert case["all_six_tv"] > 0.01
            assert case["later_difference"] > 0.015
    p = report["forward"]
    assert p["ash"]["noncoplanar"] - p["oak"]["noncoplanar"] > 0.012
    assert p["ash"]["nonzero_simplex"] - p["oak"]["nonzero_simplex"] > 0.013
    for arm in ("ash", "oak"):
        assert p[arm] == pytest.approx(p[arm + "_pooled"])
    future = receipt("future")
    assert future["panels"][0]["forecasts"]["ash"]["monitoring_total_variation"] > 0.14
    assert future["largest_receiver_difference_tv"] < 1e-9
    assert receipt("bulk")["max_frame_component_difference"] < 1e-9


def test_time_and_reflection_are_separate():
    points = np.array(receipt("bulk")["panels"][0]["ruler"]["points"])
    x = points.copy()
    x[:, 0] *= -1
    y = f.bins(x + 7)
    a, s = f.bins(points)
    assert np.array_equal(a, y[0]) and s == pytest.approx(y[1])
    h = f.spatial_bins(points)[0]
    assert np.any((a == 0) & (h > 0))
    assert not np.any((a > 0) & (h == 0))
