"""Test a common stationary clock on the two signed guide transmissions."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, expm, solve, toeplitz

from ..row_28 import guide_current as gc

OUT = Path(__file__).with_suffix(".json")
WINDOWS = (3, 320, 640, 768)


def readings():
    """Receiver, sender, lag. Include the translated local return as a control."""
    size, start = gc.geometry(770)
    n = max(WINDOWS)
    assert start + 7 + 2 * (n - 1) < size
    psi = np.zeros((size, 2, 2), complex)
    out = np.empty((2, 2, n), complex)
    for j in range(2):
        i = start + 4 * j
        psi[i : i + 4, j] = gc.PILOTS
    for lag in range(n):
        for j in range(2):
            i = start + 4 * j
            amp = psi[i : i + 4].transpose(1, 0, 2)
            rates = (1 + np.stack((amp.real, amp.imag), axis=-1)) / 2
            out[j, :, lag] = gc.ordered(rates)
        if lag + 1 < n:
            for offset in (0, 1):
                links = psi[offset : size - offset].reshape(-1, 2, 2, 2)
                odd = (links[:, 0] - links[:, 1]) * (1 - np.exp(-2j * gc.RATE)) / 2
                links[:, 0] -= odd
                links[:, 1] += odd
    return out


def check(home, away, forward, reverse):
    """First two columns of S_A^-1 D_A and S_B^-1 H*, no modular log."""
    c, s = toeplitz(home), toeplitz(away).real
    h = toeplitz(forward, reverse.conj())
    x = solve(c.real, c.imag[:, :2], assume_a="pos")
    y = solve(s, h.conj().T[:, :2], assume_a="pos")
    t = x.T @ h @ y
    floor = min(np.min(2 * np.diag(g) - abs(g).sum(axis=1)) for g in (c.real, s))
    assert floor > (0.49 if len(home) == 3 else 0.0016)
    assert max(np.linalg.norm(x), np.linalg.norm(y)) < 1.6
    assert max(abs(h).sum(axis=0).max(), abs(h).sum(axis=1).max()) < 1.2
    return t[0, 1] + t[1, 0].conjugate()


def joint(home, cross):
    """Exact three-stop symmetry. Combine the sum and difference clocks."""
    a, h = toeplitz(home), toeplitz(cross)
    gram = np.block([[a, h], [h, a]])
    pieces = []
    for c in (a + h, a - h):
        local = solve(c.real, c.imag, assume_a="pos")
        w = np.sqrt(-np.trace(local @ local) / 2)
        pieces.append((2 * np.arctanh(w) / w) * local)
    left, right = pieces
    p, q = (left + right) / 2, (left - right) / 2
    gen = np.block([[p, q], [q, p]])
    assert np.max(abs(gen.T @ gram + gram @ gen)) < 1e-12
    return gram, gen


def sweep(home, cross):
    """Changes of the joint invariant for A at the left edge and just right of centre."""
    n = len(home)
    values = np.zeros(4)
    for sign in (1, -1):
        c = toeplitz(home + sign * cross)
        s = c.real
        cholesky(c)
        cholesky(s - 1e-4 * np.eye(n))
        x = c.imag[:, [0, 1, n // 2, n // 2 + 1]]
        y = solve(s, x, assume_a="pos")
        assert np.linalg.norm(y, axis=0).max() < 4
        assert np.linalg.norm(s @ y - x) < 1e-12
        values += np.sum(x * y, axis=0) / 2
    return values[1::2] - values[::2]


def report():
    data = readings()
    assert np.max(abs(data[0, 0] - gc.theory(max(WINDOWS) - 1))) < 1e-12
    assert np.max(abs(data[1, 1] - data[0, 0])) < 1e-12
    result = {}
    for n in WINDOWS:
        a, b = data[0, 0, :n], data[1, 1, :n]
        z = check(a, b, data[0, 1, :n], data[1, 0, :n])
        result[str(n)] = [round(float(z.real), 10), round(float(z.imag), 10)]
    assert np.max(abs(data[0, 1] - data[1, 0])) < 1e-12
    gram, gen = joint(data[0, 0, :3], data[0, 1, :3])
    witness = np.array([1, 0, -1, 36, 0, -36]) / 36
    score = witness @ gram.real
    assert np.max(abs(score[:3])) < 1e-12
    return {
        "first_taps": [1542, 1546],
        "writes_per_sweep": 2,
        "lag_two_AB_BA": gc.real_array(data[[0, 1], [1, 0], 2], 8),
        "residual_01": result,
        "joint_sweep_edge_centre": {
            str(n): sweep(data[0, 0, :n], data[0, 1, :n]).round(12).tolist()
            for n in WINDOWS[1:]
        },
        "joint_three": {
            "derivative_A1": gen[:, 1].round(10).tolist(),
            "minimum_local_error": round(
                float(score @ gen[:, 1] / np.sqrt(score @ witness)), 10
            ),
            "witness_at_one_eighth": round(float(score @ expm(gen / 8)[:, 1]), 10),
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
