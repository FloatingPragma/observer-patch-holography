"""Pin calibration, exact receipt comparisons and Arc transfer checks."""

import json
from math import exp, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest

from . import optical


def test_step_from_pins_alone_and_calibration_control():
    rate = np.zeros((optical.WIDTH, 2, 4))
    rate[0, 0, 3] = 10000
    rate[:, :, 0] = np.arange(optical.WIDTH)[:, None]
    rate[:, :, 1] = np.array([10000.0, 3000.0])
    rate[:, :, 2] = rate[:, :, 0] + 0.04 * rate[:, :, 1]
    read = optical.step(dict(rate=rate), coverage=0.995)
    assert abs(read["du"] - 0.08) < 1e-14
    for bound in read["interval"]:
        c = bound / 2
        pivot = (read["pin_difference"] - c * read["rate"]) / sqrt(
            optical.WIDTH * (6 + 3 * c * c)
        )
        assert abs(abs(pivot) - NormalDist().inv_cdf(0.9975)) < 1e-10
    rate[:, :, [0, 2]] *= 1.125
    assert abs(optical.step(dict(rate=rate))["du"] - 0.09) < 1e-14
    with pytest.raises(ValueError, match="incomplete"):
        optical.step(dict(rate=rate[:-1]))
    with pytest.raises(ValueError, match="no impulse"):
        optical.step(dict(rate=0 * rate))


def test_receipt_change_and_fixed_schedule_alarm():
    with pytest.raises(ValueError, match="different lo"):
        optical._same({}, dict(lo=np.array([0.0])), {}, dict(lo=np.array([-0.0])))
    # One rate after a fixed drive, before the drift. Use a large known mean.
    k = np.array([1.0])
    a, b = np.array([-1 / 6]), np.array([1 / 3])
    var = 1.5 * (1 + 1 / 36) + 1 / 12 + 1.5
    probability = optical._false_alarm(k, [[240]], np.ones(1), a, b)
    np.testing.assert_allclose(
        probability, 2 * exp(-(16**2) / (2 * var)), rtol=1e-12, atol=0
    )


def test_received_field_transfer():
    result = optical.audit()
    inboxes = result["inboxes"]
    saved = json.loads(Path(optical.__file__).with_suffix(".json").read_text())
    assert saved["inboxes"] == inboxes
    for name, source in (
        ("early", "arc"),
        ("late", "arc"),
        ("horizon", "arc"),
        ("vacuum", "rise"),
    ):
        assert inboxes[name]["field_sha256"] == inboxes[source]["field_sha256"]
        assert inboxes[name]["records_sha256"] == inboxes[source]["records_sha256"]
    for name in ("rise", "early_late"):
        row = result[name]
        cal = row["calibration"]
        low, high = cal["interval95"]
        assert low < row["nominal"] < high
        assert all(low < v < high for v in row["spacing"].values())
        assert row["interval_mismatch"] < 0.0055
        assert row["wrong_gain_forward_min"] > 1.59
        assert row["wrong_gain_reverse_max"] < 0.80
        assert max(p["held"] for ch in row["fits"].values() for p in ch) < 0.012
        assert abs(cal["du"] - saved[name]["calibration"]["du"]) < 1e-12
    folder = Path(optical.arc.__file__).parent
    previous = json.loads((folder / "response.json").read_text())["series"]
    nominal = result["early_late"]["nominal_inference"]
    for key in ("forward", "reverse"):
        for quantity in ("ratio", "depth"):
            np.testing.assert_allclose(
                nominal[key][quantity], previous[key][quantity], rtol=1e-6
            )
    quiet = json.loads((folder / "quiet.json").read_text())
    actual = result["early_late_quiet"]
    assert actual["prefix"] == 96
    assert actual["source_alarm_upper"] < 1.81e-46
    assert max(row["comparison_alarm_upper"] for row in actual["comparison"]) < 1.81e-46
    assert actual["comparison"][1]["adaptive_tv_upper"] < 0.00645
    assert actual["comparison"][2]["adaptive_tv_upper"] < 0.06239
    assert actual["vacuum_tv_upper"] < 0.03441
    np.testing.assert_allclose(
        actual["vacuum_tv_upper"], quiet["quiet"][-1]["vacuum_tv_upper"]
    )
    assert actual["later"][-1]["excess_upper95"] is None
    np.testing.assert_allclose(
        actual["later"][-1]["chi2"], quiet["check"][-1]["chi2"], rtol=1e-6
    )
