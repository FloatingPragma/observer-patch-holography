"""At zero bridge strength compare three symmetric inputs on the same three counts."""

import numpy as np
from scipy.linalg import expm, schur

from . import joined_action as a


def test_isolated_clock_and_turn():
    guide, side, v, _ = a.j.setup()
    k, theta, steps, wait, cols = a.j.controls(guide, side, v)
    reflect = np.eye(90)[[guide.words.index(w[::-1]) for w in guide.words]]
    complement = np.eye(6)[
        [side.words.index(tuple({0: 4, 4: 0, 5: 5}[j] for j in w)) for w in side.words]
    ]
    odd = np.flatnonzero(np.linalg.norm(complement @ cols + cols, axis=0) < 1e-12)
    np.testing.assert_array_equal(odd, [1, 3, 5])
    lo, h = cols[:, odd[[0, -1]]].T
    ll, hh = np.kron(lo, lo), np.kron(h, h)
    z = (np.kron(lo, h) + np.kron(h, lo)) / np.sqrt(2)
    phi = (ll + hh) / np.sqrt(2)
    x = np.column_stack((ll, hh, z, phi))
    launch = v @ x
    b = next(b for key, b, _ in a.sectors(guide) if key == 1)
    assert b.shape == (90, 18)
    assert np.linalg.norm(reflect @ launch - launch) < 1e-12
    assert np.linalg.norm(b @ b.T @ launch - launch) < 1e-12

    # Isolate with a real electric wait at count three, matching both local histories.
    live = launch.copy()
    for n in range(4):
        assert np.linalg.norm(live - v @ x) < 1e-12
        u, w = x[:, 2].reshape(6, 6), x[:, 3].reshape(6, 6)
        assert np.linalg.norm(u @ u.conj().T - w @ w.conj().T) < 1e-12
        assert np.linalg.norm(u.T @ u.conj() - w.T @ w.conj()) < 1e-12
        if n < 3:
            half = expm(-1j * side._generator((*side.layers, ())[n]))
            x = np.kron(half, half) @ x
            live = (*steps[:2], wait)[n] @ live
    scale = theta[1] + theta[5]
    plus = np.sum(abs(launch + np.exp(1j * scale) * live) ** 2, axis=0) / 4
    assert abs(plus[2] - 1) < 1e-12
    assert abs(plus[3] - (1 + np.cos(theta[5] - theta[1])) / 2) < 1e-12
    assert 0.1483873 < plus[3] < 0.1483874

    # Trace and range after returning along the simple sector-1 bridge path.
    stop = wait @ steps[1] @ steps[0]
    trace = np.trace(
        b.T @ sum(guide._generator(g) for g in (*guide.layers[:2], ())) @ b
    )
    diag, basis = schur(b.T @ stop @ b, output="complex")
    phases = -np.angle(np.diag(diag)) % (2 * np.pi)
    assert abs(trace - phases.sum() - 2 * np.pi) < 1e-11
    assert abs(phases.min() - 0.41329891) < 1e-8
    phases[phases.argmin()] += 2 * np.pi
    assert np.ptp(phases) < 2 * np.pi - 0.173
    rays = b @ basis
    assert np.linalg.norm(stop @ rays - rays * np.exp(-1j * phases)) < 1e-11
    price = (rays * phases) @ rays.conj().T
    target = np.array([2 * theta[1], 2 * theta[5] - 2 * np.pi, scale])
    assert np.linalg.norm(price @ launch[:, :3] - launch[:, :3] * target) < 1e-11
    np.testing.assert_allclose(
        target, [2.16844599, 0.58670109, 4.51916619], atol=1e-8, rtol=0
    )
    means = (abs(rays.conj().T @ launch) ** 2).T @ phases
    assert abs(means[2] - means[3] - np.pi) < 1e-11
    assert abs(means[0] + means[1] - 2 * means[2] + 2 * np.pi) < 1e-11

    # Exact errors in half-turns for the short lifts. One full local turn
    # affects LL or HH twice as much as Z. A constant shifts all three.
    mismatch = np.array([0, 2, 0])
    low, high, scalar = np.array([[2, 0, 1], [0, 2, 1], [1, 1, 1]])
    contrast = np.array([1, 1, -2])
    np.testing.assert_array_equal(contrast @ np.stack((low, high, scalar)).T, [0, 0, 0])
    assert contrast @ mismatch == 2 and abs(contrast).sum() == 4
    # Common turns leave at least two units of error on HH.
    assert mismatch[1] % (2 * high[1]) == 2
    # Independent turns leave an integral, nonzero error vector. The three
    # bounds 2, 1, 1/2 are attained on these three means.
    assert abs(mismatch).max() == 2
    assert abs(mismatch - high).max() == 1
    assert abs(2 * (mismatch - high) + scalar).max() == 1
    launch_local = np.column_stack((ll, hh, z))
    bare = np.diag(launch_local.conj().T @ k @ launch_local).real
    np.testing.assert_allclose(bare - means[:3], np.pi * mismatch, atol=1e-11, rtol=0)
