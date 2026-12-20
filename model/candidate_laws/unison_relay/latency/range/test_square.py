"""Receiver measurements, a control on the travel bound and timing countermodels."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...echo.test_echo import compare
from . import square


def test_sealed_comparisons():
    result = square.report()
    compare(result, json.loads(Path(__file__).with_name("square.json").read_bytes()))
    field = result["electric"]
    assert field["rectangles"] == 1038
    for p, s in zip(square.SQUARES, field["squares"], strict=True):
        assert s["lags"] == [[3, 1], [1, 3]]
        near = 36 if p == square.SQUARES[0] else 60
        assert s["degrees"] == [[144, near], [near, 144]]
        delta = np.abs(np.array(s["half_differences"]))
        # Separate test of the response window directly on the samples.
        for a in (0, 1):
            assert delta[a, a, :3].max() < 1e-10
            assert delta[a, a, 3] > 0.0047
            assert delta[a, 1 - a, 0] < 1e-10
            assert delta[a, 1 - a, 1] > 0.13
    checks = field["compatibility"]
    assert checks["visible"] == 600 and checks["silent"] == 96
    assert checks["samples"] == 18000
    assert checks["silent_max"] < 1e-10
    for model in checks["optical_balls"]:
        assert model["max_error"] < 1e-10
        assert model["longest_five_contact_bound"] < 1
    first, second = checks["optical_balls"][:2]
    assert first["remote_times"][0] < second["remote_times"][0]
    panel = result["contact"]
    assert panel["counts"] == dict(
        other=128, fixed=192, intermediate=15, final=14, no_departure=4
    )
    assert [r["name"] for r in panel["arrivals"] if r["words_1"][-1] != 10] == [
        "fixed-38-179-1"
    ]
    assert panel["request_shift"] == pytest.approx(-1)
    for row in panel["arrivals"]:
        assert row["reply_shift"] == pytest.approx(-1)
    assert [panel["edges"][str(k)] for k in square.SQUARES[0]] == [
        [0, 1],
        [11, 12],
        [12, 17],
        [1, 5],
    ]


def test_wrong_lag_and_late_packet():
    shape = (24, 30)
    # No conclusion survives erasing a needed pulse.
    with pytest.raises(AssertionError):
        square.square(
            np.zeros(shape, int),
            np.zeros(shape, int),
            np.zeros((24, 25, 30)),
            square.SQUARES[0],
        )
    _, c = square.radar.calibration()
    early = square.forecast(c, [1, 9], 4, np.zeros((30, 30)))
    later = square.forecast(c, [1, 9], 4, np.full((30, 30), 0.9))
    np.testing.assert_array_equal(early, later)
    missing = np.zeros((30, 30))
    missing[1, 5] = 1.1
    with pytest.raises(ValueError, match="packet"):
        square.forecast(c, [1, 9], 4, missing)


def test_independent_interval_bounds():
    # Feasible fast geometry with route-dependent waiting. No model
    # for the fields here. This is a control on the arithmetic alone.
    d = np.full((2, 2), 0.25)
    waiting = np.array([[2, 0], [0, 2]], float)
    assert d.trace() <= 2
    np.testing.assert_array_equal(np.ceil(d + waiting), [[3, 1], [1, 3]])
    # Turn off the non-additive part and the bins change.
    separable = (
        waiting.mean(axis=0)[None, :] + waiting.mean(axis=1)[:, None] - waiting.mean()
    )
    assert not np.array_equal(np.ceil(d + separable), [[3, 1], [1, 3]])
    # Conversely the angular calibration itself is possible on a
    # round surface at unit angular speed, exceeding the reply budget.
    travel = np.deg2rad([[144, 36], [36, 144]])
    np.testing.assert_array_equal(np.ceil(travel), [[3, 1], [1, 3]])
    assert np.trace(travel) > 2
