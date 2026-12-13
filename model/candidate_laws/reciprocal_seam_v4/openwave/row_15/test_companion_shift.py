"""Independent colour and neutral commutants, stationary traces and controls."""

import json
from itertools import permutations
from pathlib import Path

import numpy as np
import sympy as sp

from . import companion_shift as c
from ...runner import check


def test_colour_commutant():
    labels = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    signed = c.e.m.camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    b = sp.Matrix([signed.get(t, 0) for t in labels])
    assert b.shape == (90, 1) and b.dot(b) == 48
    moves = [
        [labels.index(t[:k] + t[k : k + 2][::-1] + t[k + 2 :]) for t in labels]
        for k in range(5)
    ]
    # Grow the integer orbit, without normalizing.
    j = 0
    while j < b.cols:
        for s in moves:
            trial = b.row_join(b[s, j])
            if trial.rank() > b.cols:
                b = trial
        j += 1
    assert b.cols == 5
    rows = list(b.T.rref()[1])
    inverse = b[rows, :].inv()
    equations = []
    for s in moves:
        a = inverse * b[[s[i] for i in rows], :]
        assert b * a == b[s, :] and a.trace() == -1
        equations.append(
            sp.kronecker_product(a, sp.eye(5)) - sp.kronecker_product(sp.eye(5), a.T)
        )
    assert sp.Matrix.vstack(*equations).rank() == 24


def test_neutral():
    swaps = []
    for i, j in c.NEUTRAL:
        order = list(range(4))
        order[i], order[j] = j, i
        s = [
            c.NEUTRAL.index(tuple(sorted(order[t] for t in pair))) for pair in c.NEUTRAL
        ]
        swaps.append(np.eye(6, dtype=int)[s])
    np.testing.assert_array_equal(sum(swaps), 6 * c.K)
    assert sp.Matrix(sum(swaps)).eigenvals() == {0: 2, 2: 3, 6: 1}
    system = [np.kron(a, np.eye(6)) - np.kron(np.eye(6), a) for a in swaps]
    assert sp.Matrix(np.vstack(system).astype(int)).rank() == 33


def test_stationary_trace():
    data = c.e.m.sector(12)[0]
    w, _, _, cuts = data
    # In a normalized sector trace only equal-charge signs contribute.
    q = np.where(w == 4, 0, w)
    assert np.sum(cuts**2) == 52 * len(w)
    for k in range(11):
        equal = q[:, k] == q[:, k + 1]
        for t in (0, 1 / 3, 1):
            sign = np.where(q[:, k] == 0, t, np.where(q[:, k] == 1, -1 / 5, 1))
            assert abs(11 * np.mean(equal * sign) - (t - 1 / 3)) < 1e-14
        stay, hop, swap = c.e.m.release.block(k, c.e.m.RATE, *data)
        assert np.min(abs(stay)) > 0.69 and np.min(abs(hop[~equal])) > 0.69
        assert np.max(abs(cuts[:, k] ** 2 - cuts[swap, k] ** 2)) <= 36


def test_replay_and_control():
    saved = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    check(c.read(), saved)
    a, b, n_plus, p_plus, n_minus, p_minus, split = saved["raw_first_sweep"]
    assert a - b > 0.05 and split < 10.79
    assert n_plus - p_plus < -0.10 and n_minus - p_minus < -0.10
    assert p_minus - p_plus > 0.78
    baseline = 52 / 27 + 11 * np.pi / 4
    for r in saved["readings"]:
        np.testing.assert_allclose(
            r["odd"], np.array([4, 4, 3, 4, 5, 4, 4]) / 12, atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(
            r["stationary_radians_per_sweep"],
            baseline + np.pi / 24 * np.array([0, 0, -1, 0, 1, 0, 0]),
            atol=1e-12,
            rtol=0,
        )
        weights = np.array(r["weights"])
        np.testing.assert_allclose(
            (weights[2:4] + weights[4:6]) / 2, weights[:2], atol=1e-12, rtol=0
        )
    data, spaces, ids = c.e.m.sector(12)
    v, _, _, floor = c.e.setup(data, spaces, ids)
    x = c.samples(v, floor, c.e.projection()[1], data)
    np.testing.assert_array_equal(abs(x[:, :, 2:4]), abs(x[:, :, 4:6]))
