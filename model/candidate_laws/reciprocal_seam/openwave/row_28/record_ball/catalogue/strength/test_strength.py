"""Verify the recorded settings, interference, count forecast and common loss."""

from fractions import Fraction as F
import json
from math import pi, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.catalogue.strength import (
    read,
)

RECEIPT = json.loads((read.HERE / "record.json").read_bytes())


def test_same_circuit():
    assert read.record() == RECEIPT
    a, b = RECEIPT["replays"]
    assert abs(a["visibility"] ** 4 - b["visibility"]) < 2e-12
    u, v = [
        (1 - 2 * p1) / (1 - 2 * p0) for p0, p1 in [r["probabilities"] for r in (a, b)]
    ]
    assert abs(2 * u * u - 1 - v) < 2e-11
    old = json.loads((read.source.HERE / "readings.json").read_bytes())["examples"][0]
    assert old["formed"] == RECEIPT["partners"] and old["face"] == RECEIPT["faces"]
    assert abs(a["visibility"] ** 9 - old["visibility"]) < 2e-12


def test_blind_field_trace():
    """Integrate the two-output amplitudes on c5. The direct seam phase is common."""
    nodes, weights = np.polynomial.hermite.hermgauss(48)
    variance = 18 * 7 / sqrt(7 * (1 - 7 / 36))
    swap = np.array([[0, 1], [1, 0]])
    for r in RECEIPT["replays"]:
        for y0, predicted in enumerate(r["probabilities"]):
            mass = np.zeros(2)
            for y, w in zip(y0 + nodes * sqrt(2 * variance), weights, strict=True):
                a = np.exp(1j * r["turns"] * y / 18)
                tour = np.diag([a, a.conjugate()])
                t = tour.conj().T @ swap @ tour
                pulse = (np.eye(2) + 1j * t) @ (np.eye(2) - 1j * swap) / 2
                mass += w * abs(pulse[:, 0]) ** 2 / sqrt(pi)
            np.testing.assert_allclose(
                mass, [1 - predicted, predicted], atol=1e-12, rtol=0
            )


def test_common_loss_and_erasure():
    eta = 0.8
    rows = RECEIPT["replays"]
    vs = [eta * row["visibility"] for row in rows]
    sums = [sum(map(F, row["work"])) for row in rows]
    recovered = read.common_loss(vs, sums, F(11, 18))
    np.testing.assert_allclose(recovered, [1 / 3, eta], atol=1e-11, rtol=0)
    for row in rows:
        p0, p1 = [eta * p + (1 - eta) / 2 for p in row["probabilities"]]
        arrival, noise, _ = read.clocks(p0, p1, list(map(F, row["work"])), F(11, 18))
        assert abs(arrival - 1 / 3) < 2e-10 and noise > 1 / 3 + 0.05
    vs[1] *= 0.9
    assert abs(read.common_loss(vs, sums, F(11, 18))[0] - 1 / 3) > 0.03
    with pytest.raises(ValueError):
        read.common_loss([0, 0], sums, F(11, 18))
    with pytest.raises(ValueError):
        read.clocks(0.5, 0.5, [5, 2], F(11, 18))


def test_forecast():
    eps = RECEIPT["probability_margin"]
    for row in RECEIPT["replays"]:
        p0, p1 = row["probabilities"]
        lo, hi = np.array(row["count_envelope"])
        for i in (-1, 1):
            for j in (-1, 1):
                forecast = read.clocks(
                    p0 + i * eps, p1 + j * eps, list(map(F, row["work"])), F(11, 18)
                )
                assert np.all(forecast > lo) and np.all(forecast < hi)
    (a, b), (c, d) = np.array([row["count_envelope"] for row in RECEIPT["replays"]])
    assert max(b[:2] / c[:2]) < 1.003 and min(a[:2] / d[:2]) > 0.997
    assert b[2] / c[2] < 0.721
