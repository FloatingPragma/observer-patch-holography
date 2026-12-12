"""Independent channel checks, null detectors and corrupted receipts."""

import json
from math import exp, log, sqrt
from statistics import NormalDist

import numpy as np
import pytest

from .witness import HERE, inputs, gain, matches, result, visibility


def receipt():
    return json.loads((HERE / "readings.json").read_text())


def test_counts_and_tails():
    bank = receipt()
    g = bank["geometry"]
    assert matches(result(inputs(), g), bank)
    for q, row in bank["rows"].items():
        p, r = [
            NormalDist(mu, g["sigma"]).cdf(row["thresholds"][1]) for mu in g["means"][q]
        ]
        b = 2 * sqrt((1 - p) * (1 - r)) / (2 - p - r)
        assert abs(b - row["visibility_upper"]) < 1e-12
        assert b < row["analytic_upper"] < row["interval"][0]
    assert bank["minimum_extra_nats"] > 1.68e-7


def test_capacity():
    # Achievability by direct communication matrices. Equal divergences
    # of all used columns from the mean give the dual upper bound.
    for i in [0, 1]:
        u, v = [r["interval"][i] for r in receipt()["rows"].values()]
        for kind, ordinary, vis in [("five", 2, [u]), ("fourteen", 6, [u, v])]:
            n = ordinary + 2 * len(vis)
            law = np.eye(n)
            weights = np.ones(n)
            for j, f in enumerate(vis):
                k = ordinary + 2 * j
                p = (1 + f) / 2
                law[k : k + 2, k : k + 2] = [[p, 1 - p], [1 - p, p]]
                weights[k : k + 2] = exp(p * log(p) + (1 - p) * log(1 - p))
            mean = law @ (weights / weights.sum())
            expected = receipt()["stock_capacity_bounds"][i][kind]
            for col in law.T:
                assert (
                    abs(sum(a * log(a / b) for a, b in zip(col, mean) if a) - expected)
                    < 1e-12
                )


def test_incompatible_controls():
    # Lost displacement, a phase-blind replacement and zero or invalid signal.
    for d, b, f in [
        (0.1, 1, 0.99),
        (0.1, 0.9, 0),
        (0, 0.9, 0.99),
        (0.1, 0.9, float("nan")),
    ]:
        with pytest.raises(ValueError):
            gain(d, b, f)
    wrong = inputs()
    wrong["calibration"]["stationary"]["4"]["low"]["count"] += 100000
    with pytest.raises(ValueError):
        visibility(wrong, 4)
    g = receipt()["geometry"]
    g["means"]["1"].reverse()
    with pytest.raises(ValueError):
        result(inputs(), g)
    damaged = receipt()
    del damaged["rows"]["1"]
    assert not matches(receipt(), damaged)


def test_added_bit_balance():
    # Each word takes part in one resonant move of each charge magnitude.
    rows = [
        m
        for m in inputs()["shell"]["moves"]
        if m["end"] is not None and m["end"] != m["start"]
    ]
    extra = np.zeros(10)
    for q, row in receipt()["rows"].items():
        a, b = row["thresholds"]
        d = row["bit_probability"]
        for mu in receipt()["geometry"]["means"][q]:
            gauss = NormalDist(mu, receipt()["geometry"]["sigma"])
            assert abs(gauss.cdf(a) + 1 - gauss.cdf(b) - d) < 1e-10
        participants = [m["start"] for m in rows if abs(m["write"]) == int(q)]
        assert sorted(participants) == list(range(10))
        extra[participants] -= d * log(d) + (1 - d) * log(1 - d)
    assert np.ptp(extra) < 1e-13 and min(extra) > 0
