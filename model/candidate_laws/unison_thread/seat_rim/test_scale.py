"""Independent finite geometry and intensity checks."""

from itertools import product
import json
from math import asin, cos, erf, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from ..reading_check import check_readings
from . import read, run, scale

HERE = Path(__file__).parent


def test_angular_calibration():
    u = np.ones(4) / 2
    axes = np.array(
        [[read.polarity(read.FIRST, h, a) / 2 for h in read.FIRST] for a in range(3)]
    )
    frame = np.vstack([u, axes])
    np.testing.assert_allclose(frame @ frame.T, np.eye(4))
    for m, g in product((0, 1), repeat=2):
        params = read.stat(m, g)
        d = params["d"]
        q = params["q"]
        for a in axes:
            plus = (1 + 2 * a * d) / 4
            minus = (1 - 2 * a * d) / 4
            left = np.sqrt(plus)
            right = np.sqrt(minus)
            np.testing.assert_allclose(left + right, 2 * cos(params["angle"] / 2) * u)
            x = np.arccos(left @ right)
            assert x == pytest.approx(params["angle"])
            assert q * sin(x) ** 2 == pytest.approx(params["b"])
            assert cos(x) > sqrt(3) * sin(x)
            # An outcome alone without the selection sign cannot recover the split.
            np.testing.assert_allclose((plus + minus) / 2, u * u)
            # Holding the other outcome at equal probabilities removes the effect.
            assert (a @ (u * u)) == pytest.approx(0.0)


def test_finite_stock():
    for q, d in ((0.5, 0.0), (0.75, 0.4), (0.95, 0.35)):
        # The gate and two binary reports form a product trial. A no-gate
        # comparison uses the fair bit even when the low-side vacancy was seen.
        y = sum(
            (q if gate else 1 - q) * (1 + a * d) * (1 + b * d) / 8
            for gate, a, b, t in product((0, 1), (-1, 1), (-1, 1), (-1, 1))
            if (a == b if gate else t == 1)
        )
        assert 2 * y - 1 == pytest.approx(q * d * d)
        for y0 in (y, 0.5, 0.6):
            f = (y + 1 - y0) / 2
            p = np.array([f] + [(1 - f) / 4] * 4)
            S = -np.dot(p, np.log(p))
            K = f * log(4)
            assert S + K <= log(8) + 1e-12
            assert (S + K == pytest.approx(log(8), abs=1e-12)) == (y == y0)
            assert K - log(4) / 2 == pytest.approx(
                scale.COST * (q * d * d - (2 * y0 - 1))
            )


def test_fixed_volume_and_metric_choice():
    report = scale.report()
    check_readings(report, json.loads((HERE / "scale.json").read_bytes()))
    for m, p in report.items():
        a, b = p["ref"], p["change"]
        assert a["volume"] == pytest.approx(b["volume"], abs=1e-12)
        assert a["angle"] == pytest.approx(asin(erf(a["width"] / sqrt(2))))
        for value in p["local"].values():

            def difference(step):
                return np.array(
                    scale.direct(a["q"], a["angle"], value["m"], value["dm"], step)
                )

            h = 1e-5
            np.testing.assert_allclose(
                (difference(h) - difference(-h)) / (2 * h),
                [value["dA"], value["dK"]],
                rtol=0,
                atol=5e-8,
            )
        assert p["local"]["294"]["price"] == pytest.approx(log(4) / (64 * pi))
        assert p["local"]["0"]["price"] is None and p["local"]["0"]["dK"] > 0
        assert 0 < p["signal"] < p["imposed_angle_control"] / 10
        assert p["standard_errors"] < 0.02
    assert (
        report["0"]["local"]["joint"]["price"]
        > 2 * report["1"]["local"]["joint"]["price"]
    )


def test_own_observation_without_other_end():
    # Each pair has the same word here and different answers on the next slot.
    assert read.at_zero([10, 12, 40], [16, 3, 64]) == 2
    assert read.at_zero([10, 12, 40], [3, 16, 64]) == 3
    assert read.at_258([12, 30, 40], [121, 259, 270]) == 257
    assert read.at_258([12, 30, 40], [121, 270, 259]) == 259
    for a in range(3):
        for h in read.FIRST:
            for coin in (-1, 1):
                assert read.score(h, 0, coin, a, a) == coin


def test_replay():
    d = read.report()
    check_readings(d, json.loads((HERE / "results.json").read_bytes()))
    assert d["n"] == len(run.BOOK)
