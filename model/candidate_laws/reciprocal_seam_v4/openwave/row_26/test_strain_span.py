"""Replay reported words on 90 colour configurations and independent pulse controls."""

from fractions import Fraction
from itertools import combinations
import json

import numpy as np
import pytest

from . import strain_span as run


def replay():
    words = np.array(run.pair.WORDS)
    names = np.eye(3)[words - 1]
    differences = (names[:, :3] - names[:, 5:2:-1]) / 2
    g = differences @ differences.transpose(0, 2, 1)
    table = np.stack(
        [
            g[:, 0, 0] - g[:, 1, 1],
            g[:, 0, 0] + g[:, 1, 1] - 2 * g[:, 2, 2],
            2 * g[:, 0, 1],
            2 * g[:, 0, 2],
            2 * g[:, 1, 2],
        ]
    )
    tensors = np.stack(
        [
            np.array(run.pair.initial((0, i, j)), float)[:, 0]
            for i, j in combinations(range(1, 6), 2)
        ]
    )
    _, s, v = np.linalg.svd(tensors, full_matrices=False)
    assert np.sum(s > 1.0e-10) == 5
    base = v[:5].T
    odd = (tensors[2] - tensors[4]) / np.sqrt(48)
    assert np.linalg.norm(odd) == pytest.approx(1)
    # A factor of the balanced density. No individual component is selected.
    launch = np.column_stack((base, odd * np.sqrt(12))) / np.sqrt(17)
    return base, launch, tensors[0, :, None] / 6, table


def pulse(x, i, j, phase):
    selection = []
    for w in run.pair.WORDS:
        y = list(w)
        y[i], y[j] = y[j], y[i]
        selection.append(run.pair.WORDS.index(tuple(y)))
    return x + (np.exp(-1j * phase) - 1) * (x - x[selection]) / 2


def turn(x, layer):
    for i in range(1 if layer == "A" else 0, 5, 2):
        x = pulse(x, i, i + 1, np.pi / 2)
    return x


def test_exact_control_and_ranks():
    data = json.loads(run.OUT.read_bytes())
    base, launch, _, table = replay()
    v, g, _, ops, z, a, b, _ = run.sample()
    for layer in (a, b, *ops):
        assert run.canon(layer * z - z * layer) == run.s.zeros(5)
    np.testing.assert_allclose(
        np.array(v * g.inv() * v.T, float), base @ base.T, atol=1e-14
    )
    np.testing.assert_allclose(
        (table**2) @ np.sum(abs(launch) ** 2, axis=1),
        np.array([1, 3, 13, 13, 13]) / 51,
        atol=1e-13,
    )
    for order, rank in (("A", 3), ("B", 4), ("AB", 5), ("BA", 5)):

        def evolve(x):
            for layer in order[::-1]:
                x = turn(x, layer)
            return x

        last = evolve(launch)
        responses = np.array(
            [x[:, None] * last - evolve(x[:, None] * launch) for x in table]
        )
        projected = (base @ base.T) @ responses
        for bank in (responses, projected):
            packed = bank.reshape(5, -1)
            assert np.linalg.matrix_rank(packed, tol=1e-10) == rank
            for blind in data["increments"][order]["blind"]:
                np.testing.assert_allclose(
                    np.array([float(Fraction(d)) for d in blind]) @ packed,
                    0,
                    atol=1e-12,
                )
        diag = [float(Fraction(d)) for d in data["increments"][order]["variances"]]
        np.testing.assert_allclose(
            np.sum(abs(projected) ** 2, axis=(1, 2)), diag, atol=1e-13
        )
        if order == "BA":
            np.testing.assert_allclose(
                np.sum(abs(responses[[0, 2]]) ** 2, axis=(1, 2)),
                [71 / 1632, 39 / 136],
                atol=1e-13,
            )


def test_interventions():
    _, reference, control, table = replay()
    score = table[0]

    def trial(x, mode, t):
        if mode == "phase":
            y = np.exp(-1j * t * score[:, None]) * x
        else:
            y = pulse(pulse(x, 0, 5, t / 4), 1, 4, -t / 4)
        return score @ np.sum(abs(turn(y, "A")) ** 2, axis=1)

    for x, mode, expected in [
        (reference, "phase", 1 / 204),
        (reference, "swap", 0),
        (control, "swap", 1 / 96),
    ]:
        eps = 1e-4
        result = (trial(x, mode, eps) - trial(x, mode, -eps)) / (2 * eps)
        assert result == pytest.approx(expected, abs=5e-11)
