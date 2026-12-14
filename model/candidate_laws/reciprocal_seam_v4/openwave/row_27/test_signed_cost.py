"""Independent operator, calibration and error checks on the direct port trials."""

import json

import numpy as np

from . import signed_cost as s
from ..row_26.history_check import compare

DATA = json.loads(s.OUT.read_bytes())


def array(x):
    return np.array(x) / s.UNIT


def test_receipt():
    compare(
        s.read(),
        DATA,
        (
            "aligned",
            "held_analysers",
            "repeats",
            "reset_repeats",
            "internal_price",
            "predicted_18",
            "observed_18",
            "predictor",
        ),
    )


def test_price_and_pulse():
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    np.testing.assert_allclose(
        s.repeat_effect(), (5 * np.eye(9) + swap) / 8, atol=1e-14, rtol=0
    )
    ref = DATA["results"]["reference"]
    w = (1 + np.cos(np.pi / 6)) / 2
    for trial in DATA["results"].values():
        r = array(trial["repeats"])
        assert np.max(abs(r - array(ref["repeats"]))) < 3e-10
        target = w * r[2] + (1 - w) * array(trial["reset_repeats"])
        assert np.max(abs(r[:2] - target)) < 3e-10
        cost = 5 / 18 + np.pi / 2 * (3 - 4 * r).sum(axis=2)
        assert np.max(abs(cost - array(trial["internal_price"]))) < 1e-9
        assert abs(cost[0, 17] - cost[2, 17] - 0.0093035232) < 2e-9
        assert (cost[0, 17] - cost[2, 17]) > 4 * np.pi * 1e-5 * 2
        held = array(trial["held_analysers"])
        diff = held[0] - held[1]
        assert abs(diff[1] + diff[0] / 2) < 2e-10
        assert np.max(abs(held[:, 2] - 1 / 3)) < 1e-10
        assert np.max(abs(held[2] - 1 / 3)) < 1e-10


def test_prediction_and_errors():
    assert 18 not in DATA["calibration"]
    coeff = array(DATA["predictor"])
    assert sum(abs(coeff[1:])) < 4.625
    assert 2e-5 * (4.625 + 1) + 1e-9 < 0.000113
    signals = []
    for trial in DATA["results"].values():
        plus, minus, idle = array(trial["aligned"])
        signed = plus - minus
        assert np.max(abs(signed[:3])) < 1e-10
        assert np.max(abs(idle - 1 / 3)) < 1e-10
        forecast = coeff @ np.r_[1, signed[np.array(DATA["calibration"]) - 1]]
        assert abs(forecast - signed[17]) < 1e-9
        signals.append(signed[17])
    diff = abs(signals[0] - signals[1])
    assert diff - 4e-5 > 0.00378
    assert diff - 2 * 0.000113 > 0.00360
