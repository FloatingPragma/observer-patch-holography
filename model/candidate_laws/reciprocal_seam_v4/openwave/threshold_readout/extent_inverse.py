"""Recover local rotation rates without a supplied frequency list."""

import numpy as np
from scipy.linalg import expm


def infer(y, epsilon=1.0e-13):
    n = y.shape[1] + 1
    m = 2 * (n - 1)
    count = len(y) - 1
    columns = np.column_stack([y[i : i + count - m].ravel() for i in range(m + 1)])
    a, b = columns[:, :-1], columns[:, -1]
    c, _, rank, sv = np.linalg.lstsq(a, b, rcond=None)
    if rank != m:
        raise ValueError("Incomplete response rank")
    step = np.diag(np.ones(m - 1), -1)
    step[:, -1] = c
    lines = np.angle(np.linalg.eigvals(step))
    assert np.count_nonzero(lines > 0) == n - 1
    prev = np.linalg.inv(np.eye(m) - step)
    bank = y[:m].T
    amp = prev[:, 0]
    total = bank @ amp
    d = np.diff(np.eye(n), axis=0)
    h = d @ d.T / 2
    rate = np.arctan2(1.0, -n / 2 * (h @ total) / np.linalg.inv(h)[:, 0])

    # Forward perturbation bound around the exact rank-m model.
    err = 2 * n * epsilon
    da, db, dy = (err * np.sqrt(z.size) for z in (a, b, bank))
    assert sv[-1] > da
    dc = (db + da * np.linalg.norm(c)) / (sv[-1] - da)
    t = np.linalg.norm(prev, 2) * dc
    assert t < 1
    bound = (
        n**2 / 2 * np.linalg.norm(amp) * (dy + np.linalg.norm(bank, 2) * t) / (1 - t)
    )
    return dict(
        least_singular=float(sv[-1]),
        held_error=float(abs(y[-1] - c @ y[-1 - m : -1]).max()),
        measured_angles=np.sort(lines[lines > 0]).tolist(),
        integrated=total.tolist(),
        rates=rate.tolist(),
        probability_error=epsilon,
        rate_error_bound=float(bound),
    )


def rival(n, g, order, signs):
    # Test a changed final contact. This is not a registered release.
    d = np.diff(np.eye(n), axis=0)
    turn = np.eye(n)
    for i in order:
        rate = g if i < n - 2 else 0.67
        turn = expm(-1j * rate * np.outer(d[i], d[i])) @ turn
    v = np.column_stack([(1 + z * signs[:, 0]) / np.sqrt(2 * n) for z in (-1j, 1j)])
    y = []
    for _ in range(4 * n + 1):
        v = turn @ v
        y.append(signs.T @ (abs(v[:, 0]) ** 2 - abs(v[:, 1]) ** 2))
    return infer(np.array(y))
