"""Checks of the conditional geometry, clocks and same-source launch windows."""

import json
from math import atanh, exp, sqrt

import numpy as np
import pytest

from . import crossed_tags as c


def test_two_unknown_affine_origins_and_uncoordinated_emissions():
    for clocks, sends in (
        (c.CLOCKS, c.SENDS),
        (((0.75, -1.0), (2.0, 0.25)), (-0.1675, -0.166, -0.1678)),
    ):
        k, H = c.compare(**c.records(0, 0, 0, clocks=clocks, sends=sends))
        assert k == pytest.approx(clocks[1][0] / clocks[0][0] * sqrt(4 / 5), abs=2e-12)
        assert H == pytest.approx(clocks[0][0] * sqrt(c.HU) * c.D, abs=2e-12)
        for A, B in [(1, 1), (1, -1), (-1, -1), (0, 1), (0.125, -0.75)]:
            z, b = c.slopes(A, B, clocks=clocks, sends=sends)
            assert z == pytest.approx(1.6 * A, abs=1e-8)
            assert b == pytest.approx(c.J * (A + B) + c.C * A, abs=1e-8)
            np.testing.assert_allclose(c.inferred(z, b), [A, B], rtol=0, atol=2e-8)


def test_calibration_control_and_saved_stamps():
    saved = json.loads(c.OUT.read_text())
    for name, t in (("positive", c.STEP), ("blank", 0), ("negative", -c.STEP)):
        assert saved[name] == pytest.approx(c.records(t, 1, 1), abs=1e-12)
    for row in saved["comparisons"]:
        A, B = row["A"], row["B"]
        x, y = row["log_clock_drift"]
        z, b = c.slopes(A, B, (x, y))
        assert z == pytest.approx(1.6 * A + y - x, abs=1e-8)
        assert b == pytest.approx(c.J * (A + B) + c.C * A + c.D * x, abs=1e-8)
        np.testing.assert_allclose((z, b), [row["z"], row["b"]], rtol=0, atol=1e-8)
    # Last comparison keeps blank geometry and spoofs the equal unit gains.
    assert A == B == 0
    np.testing.assert_allclose(c.inferred(z, b), [1, 1], rtol=0, atol=2e-8)


def test_coverage_including_translated_launch_legs():
    saved = json.loads(c.OUT.read_text())
    # |A|,|B|<=1 implies both squared radial factors >= h(1-8|t|/h_v).
    first = min(c.SENDS)
    last = max(c.SENDS) + c.D / (1 - 8 * c.STEP / c.HV)
    assert last < 0.129
    low = exp(first - atanh(c.V)) / 2
    high = exp(last + atanh(c.V)) / 2
    assert 0.01 < low < high < 0.99
    sign, N = c.sky_tensor.sign, c.sky_tensor.N
    for row in saved["forecasts"]:
        width, shift = row["width"], row["shift"]
        fresh = c.forecast(width, shift)
        for key in ("energy", "z_times_eta", "b_times_eta"):
            assert fresh[key] == pytest.approx(row[key], rel=1e-9)
        trials, _ = sign.trials(width, N, shift)
        left = sign.ORIGIN + (trials[0] - 0.5) / N
        right = sign.ORIGIN + (trials[-1] + 0.5) / N
        assert left - exp(last - atanh(c.U)) / 2 > 0.014
        assert exp(first + atanh(c.U)) / 2 - right > 0.00036
        # Absolute stops can exceed the lag horizon. Extend the blank guide.
        stops = [round((s - sign.ORIGIN) * N) for s in (low, high)]
        assert min(stops) >= 0
        lags = np.subtract.outer(stops, trials)
        assert np.abs(lags).max() <= sign.guide.HORIZON
    early, late = saved["forecasts"][-2:]
    for key in ("z_times_eta", "b_times_eta"):
        assert late[key] / early[key] == pytest.approx(17 / 15, abs=1e-10)
