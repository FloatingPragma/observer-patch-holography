from itertools import product
import json
from math import cos, pi, sin
from pathlib import Path

import numpy as np

from .study import GAMMA, Q, calibrate, history, report, start, visit


def test_replay():
    assert report() == json.loads(Path(__file__).with_name("result.json").read_text())


def test_all_affordable_quadrature_controls():
    for p, s in product((1, 4, 5), repeat=2):
        for signs in product((1, -1), repeat=4):
            for linear in (0, 0.17):
                assert history(p, s, signs, linear=linear)[1].sum() < 1e-25
            d0, gap = calibrate(s, GAMMA)
            assert abs(d0 - Q[s] ** 2 * GAMMA) < 1e-14
            assert abs(cos(gap) + sin(d0 / 2) ** 2) < 1e-14
            if not Q[p] * Q[s]:
                assert history(p, s, signs, quadratic=GAMMA)[1].sum() < 1e-25


def test_capacity_and_round_trip():
    for cap in range(9, 17):
        for direction in (1, -1):
            target = (
                [[5 / 8, 1 / 8], [1 / 8, 1 / 8]]
                if direction == 1 and cap < 16
                else [[0.5, 0.5], [0, 0]]
            )
            np.testing.assert_allclose(
                history(1, 5, (direction,), cap), target, atol=1e-14
            )
    for j in (5, 6):
        bank = start(1, 5)
        for _ in range(4):
            bank = visit(bank, j)
        assert bank == start(1, 5)


def test_transition_filter():
    # The leading response follows the charged mode frequency. No gain is fitted.
    p, s = 1, 5
    gamma = 1e-7
    for signs in product((1, -1), repeat=4):
        if sum(signs):
            continue
        prediction = abs(sum(sigma * 1j**j for j, sigma in enumerate(signs))) ** 2 / 4
        observed = (
            history(p, s, signs, quadratic=gamma)[1].sum() / (gamma * Q[p] * Q[s]) ** 2
        )
        np.testing.assert_allclose(observed, prediction, atol=1e-8, rtol=0)


def test_zero_sum_frequency_channels():
    signs = ((1, 1, -1, -1), (1, -1, 1, -1))
    for row, frequency in zip(signs, (pi / 2, pi), strict=True):
        assert sum(row) == 0
        assert abs(sum(z * np.exp(1j * k * frequency) for k, z in enumerate(row))) > 2.8
    a, b = [history(1, 5, row, quadratic=GAMMA)[1].sum() for row in signs]
    assert a - b > 0.0015
