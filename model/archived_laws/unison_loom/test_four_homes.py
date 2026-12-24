"""Audit the two cancellations without the fitted times or inherited path code."""

from itertools import product

import numpy as np
import pytest

from . import four_homes as fh


@pytest.mark.parametrize("key", fh.KEYS)
def test_four_histories(key):
    row = fh.run(key)
    assert (row["launches"], row["changed"], row["unchanged"]) == (48, 72, 24)
    assert row["sphere"]["errors"] == 0 < row["swapped"]["errors"]
    for name in ("parents", "interior"):
        assert not any(row["requirements"][name].values())
    for name in ("contacts", "consent"):
        assert row["requirements"][name]["additional"] == 8

    # Trace the earlier references explicitly, without all-pairs distances.
    info = fh.packet(key)[0]
    for i, home in enumerate(fh.HOMES):
        ancestors = {home}
        first = {}
        for gap in range(1, 21):
            ancestors |= {j for a in ancestors for j in info["neighbors"][a]}
            for h in ancestors:
                first.setdefault(h, gap)
        assert [first[h] for h in fh.HOMES] == row["parent_lags"][i]


def test_margin_and_both_directions():
    d = fh.sphere_lags()
    for delta in product((-1, 1), repeat=6):
        trial = d.copy()
        trial[np.triu_indices(4, 1)] += delta
        trial = np.maximum(1, np.triu(trial, 1) + np.triu(trial, 1).T)
        assert not any(fh.comparisons(trial).values())
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            broken = d.copy()
            if abs(i-j) == 2:
                broken[i, j] = 18
                assert fh.comparisons(broken) == {"missed": 0, "additional": 2}
            else:
                broken[i, j] = 13
                assert fh.comparisons(broken) == {"missed": 3, "additional": 0}


def test_round_witness_and_retiming():
    # Recover the long-run comparison order from actual spherical positions.
    x = np.sqrt(.99)
    u = np.array([[x, 0, .1], [0, x, -.1], [-x, 0, .1], [0, -x, -.1]])
    np.testing.assert_allclose(np.linalg.norm(u, axis=1), 1)
    arc = np.arccos(np.clip(u @ u.T, -1, 1))
    w = np.arange(37)
    order = w[None, :] - w[:, None]
    d = fh.sphere_lags()
    for a in (-1, 0, 1):
        times = .15*w[:, None] + a*.001*np.sin(w[:, None]+np.arange(4))
        for i, j in product(range(4), repeat=2):
            elapsed = times[None, :, j] - times[:, None, i]
            actual = (elapsed > 0) & (elapsed >= arc[i, j])
            np.testing.assert_array_equal(actual, order >= d[i, j])
    # Chord lengths with the same time assignments give earlier arrivals.
    assert np.linalg.norm(u[0]-u[2]) < 14*.15 < arc[0, 2]

def test_endpoint_delays_and_selective_wait():
    # Exhaust collinear examples including coincident sites and asymmetric delays.
    x = np.array(list(product(range(3), repeat=4)))
    ab = abs(x[:, :, None]-x[:, None, :])
    for send in product((0, 3), repeat=4):
        receive = np.roll(send, 1)
        cost = ab + np.array(send)[:, None] + receive[None, :]
        offset = (np.array(send)-receive)/2
        symmetric = cost-offset[:, None]+offset[None, :]
        np.testing.assert_array_equal(symmetric, (cost+cost.transpose(0, 2, 1))/2)
        squares = symmetric**2
        sides = sum(squares[:, i, (i+1) % 4] for i in range(4))
        assert np.all(squares[:, 0, 2]+squares[:, 1, 3] <= sides)

    # Allowing the delay to depend on the pair makes a flat square work.
    square = 10.5*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    lag = np.linalg.norm(square[:, None]-square[None, :], axis=2)
    lag[lag > 11] += 4.5
    np.testing.assert_array_equal(np.maximum(np.ceil(lag), 1), fh.sphere_lags())
