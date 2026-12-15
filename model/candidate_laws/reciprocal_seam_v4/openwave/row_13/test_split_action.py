"""Independent checks of the pulse budget, channel and opposed trajectories."""

from fractions import Fraction as Q
import json
from math import asin, cos, pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import split_action as a

DATA = json.loads(a.OUT.read_bytes())
UNIT = DATA["unit"]


def test_replay():
    result = a.read()
    for side in ("N", "P"):
        x, y = DATA[side], result[side]
        assert x["free"] == y["free"]
        assert x["pulses"] == y["pulses"]
        assert x["hold_once_then_stop_eight"] == y["hold_once_then_stop_eight"]
        for u, v in zip(x["visits"], y["visits"], strict=True):
            for key in u:
                np.testing.assert_allclose(u[key], v[key], atol=3, rtol=0)
    for key in DATA.keys() - {"N", "P"}:
        assert DATA[key] == result[key]


def test_gap_and_holds():
    # The occupied-rank question and the generator difference use distinct inputs.
    for side in ("N", "P"):
        g, cols = a.F.panel(side)
        w = g.data[0]
        gap = cols[:, :1440]
        hole = (w == 0).argmax(axis=1)
        left = np.sum((w == 1) & (np.arange(10) < hole[:, None]), axis=1)
        keep = (hole > 0) & (hole < 9) & ((left == 0) | (left == 6))
        kill = np.where(left == 3, 1, 0)
        np.testing.assert_allclose(
            np.asarray(gap.multiply(gap.conj()).sum(1)).reshape(-1, 5),
            keep[:, None] + kill[:, None] * abs(g.det) ** 2,
            atol=1e-13,
            rtol=0,
        )
        err = gap.T @ gap - a.F.eye(1440)
        assert abs(err).max() < 1e-12
        for row in a.F.LAYERS:
            for k in row:
                held = tuple(i for i in row if i != k)
                diff = g.generator(row) - g.generator(held)
                p = (g.eye - g.gates[k][0]) / 2
                assert abs(p @ p - p).max() < 1e-12
                assert abs(diff - pi / 2 * p).max() < 1e-12


def test_one_shot_and_budget():
    for side, r, limit, missing, cost in (
        ("N", 0.642, 0.980, 1.183, 0.355),
        ("P", 0.611, 0.988, 1.142, 0.330),
        ("N", 0.967, 0.679, 1.767, 0.901),
        ("P", 0.972, 0.665, 1.785, 0.928),
    ):
        assert 0.5 + sqrt(r * (1 - r)) < limit
        assert 4 * asin(sqrt(r)) / pi > missing
        assert pi / 2 * (1 - (1 - r) ** 0.25) > cost
    assert 16 * pi * (1 - sqrt(cos(pi / 64))) < 0.031
    for side in ("N", "P"):
        row = DATA[side]
        assert 0.004 < min(row["hold_once_then_stop_eight"].values()) / UNIT
        assert max(row["hold_once_then_stop_eight"].values()) / UNIT < 0.017
        d = []
        for i in range(3):
            value = (
                sum(
                    v["square"][i] / 108 + pi / 2 * sum(p[i] for p in v["odd"])
                    for v in row["visits"]
                )
                / UNIT
            )
            d.append(value)
        assert abs(d[0] - d[2]) < 1e-8
        assert d[1] - d[0] - 2 * 0.00005 * (4 / 108 + 9 * pi / 2) > 2.58
        for n in (2, 8, 64):
            arm = row["pulses"][str(n)]
            p = arm["hit"][0]
            assert arm["control_hit"] == arm["hit"] == [p] * n
            assert arm["forward"] == UNIT and arm["control"] == row["free"]
            assert 0 < p < UNIT // 2
            # Exact recurrence for cos(2n d) from the measured turn probability.
            c = (1 - 2 * Q(p, UNIT)) ** 2
            x, y = Q(1), c
            for _ in range(n - 1):
                x, y = y, 2 * c * y - x
            assert abs((1 + y) / 2 - Q(row["free"], UNIT)) < Q(1, 100000)


def test_binary_turn():
    # Infer the yes ray from the difference of the input and the output.
    x = np.array([1, 1j, 0]) / np.sqrt(2)
    y = np.array([0, 0, 1j])
    for angle in (0.001, 0.21, 0.73, pi / 4):
        z, p = a.pulse(x, y, angle, x)
        d = z - x
        ray = np.outer(d, d.conj()) / a.norm2(d)
        np.testing.assert_allclose(z, expm(-1j * pi / 2 * ray) @ x, atol=1e-12)
        assert abs(a.norm2(ray @ x) - p) < 1e-12
        assert abs(abs(np.vdot(x * cos(angle) + y * np.sin(angle), z)) - 1) < 1e-12
