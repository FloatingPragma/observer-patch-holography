"""Independent controls on the quadratic-pricing experiment."""

import json
from math import pi

import numpy as np

from . import q_quadratic as q


def close(x, y):
    np.testing.assert_allclose(x, y, atol=5e-13, rtol=0)


def test_rank_and_all_placements():
    paths, _, _ = q.chart()
    z = json.loads(q.OUT.read_text())
    _, pivots, det, gain, inverse = q.design()
    assert z["calibration_indices"] == pivots
    assert len(pivots) == 54 and det == z["determinant"] == -59049
    assert z["gain"] == gain == "37"
    g, R = q.solve(z["hop_reference"], np.array(z["hop_odd"])[:, 1], inverse)
    close(g, pi / 4)
    # Recover all inventory-price differences and leave the unobserved
    # common charge term free. The incidence lift does not use the gate rates.
    S = np.zeros((11, 11))
    S[np.triu_indices(11, 1)] = R
    S = -(S + S.T) / 2
    charges = q.rail.charges()
    truth = ((charges @ paths) ** 2).sum(axis=1) / 108
    predicted = ((charges @ S) * charges).sum(axis=1)
    close(predicted - predicted[0], truth - truth[0])
    assert abs(predicted[0] - truth[0]) > 0.01


def test_terminal_forecasts_and_control():
    saved = json.loads(q.OUT.read_text())
    now = q.report()
    assert saved["manifest"] == now["manifest"] and saved["labels"] == now["labels"]
    for name in (
        "hop_reference",
        "hop_odd",
        "exchange",
        "chi",
        "max_pair_residual",
        "max_unused_hop_error",
        "max_guard_error",
        "max_held_error",
    ):
        close(now[name], saved[name])
    close(now["chi"], 1 / 108)
    assert now["held"] == saved["held"] == 786
    assert max(now["max_unused_hop_error"], now["max_guard_error"]) < 5e-13
    assert max(now["max_held_error"], now["max_pair_residual"]) < 5e-13
    for s, n in zip(saved["held_examples"], now["held_examples"], strict=True):
        assert s["index"] == n["index"]
        close(s["forecast"], n["observed"])
        close(s["observed"], n["forecast"])

    # Extra q_F²/108 at F changes only EF. The last pivot is necessary.
    settings, pivots, *_ = q.design()
    assert all(10 not in settings[t][:2] for t in pivots[:-1])
    assert settings[pivots[-1]][:2] == (5, 10)
    base = q.rates(settings[pivots[-1]])
    close(base, q.predict(pi / 4, 1 / 24))
    assert base[1] - q.predict(pi / 4, 1 / 12)[1] > 0.026


def test_degenerate_oscillators():
    # Exact example with K=I. S is the price matrix of 2H*. L adds a
    # mixed term that survives free writes but changes sign under reversal.
    Id = np.eye(2, dtype=int)
    Z = Id * 0
    J = np.array([[0, 1], [-1, 0]])
    T = np.block([[Z, Id], [-Id, Id]])
    R = np.block([[Id, Z], [Id, -Id]])
    S = np.block([[2 * Id, -Id], [-Id, 2 * Id]])
    L = np.block([[Z, J], [-J, Z]])
    for H in (S, S + L):
        assert np.array_equal(T.T @ H @ T, H)
        assert np.array_equal(H[:2, :2], 2 * Id)
        assert min(np.linalg.eigvalsh(H)) > 0.5
    assert np.array_equal(R.T @ (S + L) @ R, S - L)
    assert np.array_equal(R @ T @ R @ T, np.eye(4, dtype=int))
