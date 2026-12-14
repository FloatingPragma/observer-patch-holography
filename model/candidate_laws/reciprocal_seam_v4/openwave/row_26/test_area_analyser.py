"""Replay the pulse and receiver as actual qutrit operations."""

import json
import numpy as np

from . import area_analyser as a
from . import six_radii as s

DATA = json.loads(a.OUT.read_bytes())


def replay(j, ray, phase, p):
    n = 2 * j - 1
    v = np.eye(729, dtype=complex)[:, a.IDS]
    rows = s.ROWS[j + 2]
    v[rows] = (
        (np.eye(3) + (np.exp(1j * phase) - 1) * np.outer(ray, ray.conj()))
        @ v[rows].reshape(3, -1)
    ).reshape(3, -1, 6)
    for k in range(n):
        for e in range((j + 1 + k) % 2, 5, 2):
            v = (v + 1j * v[s.SWAP[e]]) / (1 + 1j)
    block = v[s.ROWS[3 - j]].reshape(3, -1)
    op = (p @ block).reshape(-1, 6)
    return np.einsum("ij,kji->k", op.conj().T @ op, a.DIFF).real / 12


def test_same_port():
    assert a.read() == DATA
    for ray in ([1, 1j, 1 - 2j], [2 - 3j, 1j, 0], [0, 0, 1]):
        r = ray / np.linalg.norm(ray)
        x, y, z = abs(r) ** 2
        for k in range(12):
            phi = k * np.pi / 6
            t = np.sin(phi)
            e = 1 - np.cos(phi)
            expected = [
                128 * (x + y - 2 * x * y) * t,
                -32 * x * (2 * y * (x - y) + z * (x + 2 * z)) * e,
                -16 * (x + y + x * z) * t + 20 * x * (2 * y * (1 - 2 * x) - x * z) * e,
            ]
            seen = [
                replay(j, r, phi, np.outer(r, r.conj()))[2] * 768 for j in (1, 2, 3)
            ]
            np.testing.assert_allclose(seen, expected, atol=1e-11)


def test_one_analyser_then_frozen():
    p = (
        np.diag([1, 1, 0])
        + sum(k * m for k, m in zip(DATA["fit_axis"], [a.X, a.Y, a.Z], strict=True))
    ) / 2
    np.testing.assert_allclose(p @ p, p, atol=1e-15)
    rows = np.array(
        [replay(j, np.array([1, 1, 0]) / np.sqrt(2), -np.pi / 6, p) for j in (1, 2, 3)]
    )
    local = np.array(DATA["regional_units_one_over_28800j"]) / (
        np.arange(1, 4)[:, None] * 28800
    )
    residual = rows * DATA["balance_gain"] + local
    np.testing.assert_allclose(residual[:, 2], 0, atol=1e-15)
    assert np.all(abs(residual[:, :2]) > 0.0003)
    assert rows[1, 1] > 0 and rows[1, 2] < 0
    for k in range(2):
        assert not a.DIFF[k, 2:4, 2:4].any()
        q = s.scores(a.LAUNCHES[a.ARMS[1 + k]])[0]
        assert abs(sum(q) - 3) < 1e-14
