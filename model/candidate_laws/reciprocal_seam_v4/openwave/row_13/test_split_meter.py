"""Replay local frequencies. Independently implement the two whole-guide instruments."""

from copy import deepcopy
from fractions import Fraction as Q
import json

import numpy as np
import pytest

from . import split_meter as m


def test_limits_and_stress_sign():
    report = m.run()
    assert report == json.loads(m.OUT.read_bytes())
    mark = json.loads(m.OUT.with_name("split_mark.json").read_bytes())
    for side, cap, weights in (("N", 172, (80, 100)), ("P", 199, (19, 77))):
        d = report[side]
        assert d["square_extrema"][1] == cap
        assert d["terminal_split_min"] > m.UNIT // 2
        assert d["weighted_error_max"] < d["split"] - 20000
        gains = d["milli"]["cyclic"]
        assert (gains["active_gain_min"], gains["duration_gain_min"]) == weights
        # Erasing the contrasts on the end pairs must invalidate the calibration.
        row = deepcopy(mark[side][2][0])
        for pair in row[2:]:
            pair[4:] = pair[:4]
        with pytest.raises(AssertionError):
            m.bounds(row, Q(1, 10))


def local(k, j):
    return np.kron(np.eye(2**j), np.kron(k, np.eye(2 ** (4 - j))))


def test_actual_cyclic_projector():
    # Only the two orthogonal arms of a line enter, even after permuting all copies.
    # Compute the five-guide marginals independently in the entire 32-dimensional lift.
    labels = np.arange(32).reshape((2,) * 5)
    step = np.eye(32)[labels.transpose(4, 0, 1, 2, 3).ravel()]
    coin = np.eye(32)[labels.swapaxes(0, 1).ravel()]
    yes = sum(np.linalg.matrix_power(step, i) for i in range(5)) / 5
    no = np.eye(32) - yes
    assert np.linalg.norm(yes @ no) < 1e-14
    trial = np.eye(16)[0]
    a, b = np.eye(2)
    split = np.outer(a, a)
    assert np.linalg.norm(yes @ np.kron(a, trial)) ** 2 == 1
    assert np.isclose(np.linalg.norm(yes @ np.kron(b, trial)) ** 2, 0.2)
    report = m.run()
    for side in "NP":
        p = report[side]["split"] / m.UNIT
        x = np.sqrt(p) * a + np.sqrt(1 - p) * b
        rho = np.outer(x, x)
        marked = np.diag(np.diag(rho))
        delta = np.kron(rho, np.outer(trial, trial))
        ring = yes @ delta @ yes + no @ delta @ no
        rival = 0.68 * delta + 0.32 * coin @ delta @ coin.T
        assert np.isclose(np.trace(local(split, 0) @ ring), p + 0.32 * (1 - p))
        # Also check a generic complex off-diagonal price and an eigenline price.
        for k in (
            split,
            np.array([[0.9, 0.3 + 0.4j], [0.3 - 0.4j, 1.2]]),
            np.eye(2) - rho,
        ):
            total = sum(local(k, j) for j in range(5))
            assert np.linalg.norm(yes @ total - total @ yes) < 1e-13
            assert np.isclose(np.trace(total @ (ring - delta)), 0)
            change = np.trace(k @ (marked - rho))
            assert np.isclose(np.trace(local(k, 0) @ (ring - rival)), 0.48 * change)
            if np.linalg.norm(k @ x) < 1e-13:
                assert np.isclose(k[0, 0], change / (2 * p))
                assert np.isclose(
                    np.trace(local(k, 0) @ (ring - delta)), change * (0.48 + 0.16 / p)
                )


def test_price_diagonal_effect_and_sharp_outgoing_bound():
    for side in "NP":
        p = m.run()[side]["split"] / m.UNIT
        x = np.sqrt([p, 1 - p])
        y = np.sqrt([1 - p, p]) * [1, -1]
        for a in [0, 0.5, 1]:
            for b in [0, 0.5, 1]:
                effect = a * np.outer(x, x) + b * np.outer(y, y)
                error = p * (1 - effect[0, 0]) + (1 - p) * effect[1, 1]
                assert np.isclose(error, p + (1 - 2 * p) * a)
        # Noisy coherent pointer, then price in the complementary basis.
        # Its full joint table saturates the bound at every chosen error.
        for e in (0, 1 / 40000, 0.5):
            j = np.array([[np.sqrt(1 - e), np.sqrt(e)], [np.sqrt(e), np.sqrt(1 - e)]])
            k = np.array([[0, 1], [1, 0]]) / 2
            effects = [
                np.diag(z) @ (np.eye(2) / 2 + sign * k) @ np.diag(z)
                for z in j
                for sign in (-1, 1)
            ]
            assert np.allclose(sum(effects), np.eye(2))
            v = np.ones(2) / np.sqrt(2)
            tv = sum(abs(v @ op @ v - np.trace(op) / 2) for op in effects) / 2
            assert np.isclose(tv, np.sqrt(e * (1 - e)))
