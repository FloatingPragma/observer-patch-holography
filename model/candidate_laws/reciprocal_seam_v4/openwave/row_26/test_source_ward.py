"""Use exact single-marker rows and check both measured phase contrasts."""

import json

import numpy as np
from sympy import Matrix

from . import source_ward as sw
from .history_check import compare


def test_replay():
    data = json.loads(sw.OUT.read_bytes())
    compare(
        sw.read(), data, ("repeat", "slots", "replies", "q", "flow", "force", "control")
    )
    n = data["unit"]
    for arms in data["phases"].values():
        plus, minus = arms["plus"], arms["minus"]
        for key in ("flow", "force"):
            assert plus[key] == minus[key]
        assert plus["stops"][0]["slots"] == minus["stops"][0]["slots"]
        for j in range(2):
            assert plus["stops"][j]["q"] == minus["stops"][j]["q"]
        assert plus["stops"][1]["repeat"] == 3 * n // 4
        assert minus["stops"][1]["repeat"] == 5 * n // 8
        assert plus["control"] - minus["control"] == 3 * n // 16


def marker():
    eye = np.eye(5)
    p = np.array([np.outer(v, v) / 2 for v in np.diff(eye, axis=0)])
    t = eye - (1 + 1j) * p
    rows = []
    for h in range(2):
        g = t[h] @ t[h + 2]
        q = [2 * p[0]]
        for j in range(1, 4):
            a = j - (j - h) % 2
            b = 2 * j - 1 - a
            q.append(p[a] + 2 * t[a].conj().T @ p[b] @ t[a])
        q = np.array(q + [2 * p[3]])
        d = p[2 - h]
        _, flow, _, _ = sw.sb.step(q, p, h)
        rows.append((g, np.concatenate([q, d[None]]), flow[1:-1]))
    return rows


def rank(rows):
    flat = rows.reshape(len(rows), -1)
    integer = np.c_[flat.real, flat.imag] * 128
    assert np.array_equal(integer, integer.astype(int))
    return Matrix(integer.astype(int)).rank()


def test_only_shared_spatial_weights_survive():
    turns = marker()
    systems = []
    for h, (gate, start, flow) in enumerate(turns):
        after = gate.conj().T @ turns[1 - h][1] @ gate
        assert rank(start) == 6
        a, b = (0, 3) if h == 0 else (4, 1)
        assert not start[:, a, b].any() and not flow[:, a, b].any()
        assert np.array_equal(2 * after[:, a, b].real, [0, 0, 0, 0, 0, -0.5])
        eq = [after, -start] if h else [-start, after]
        systems.append(np.concatenate([*eq, -flow]))
    linear = np.concatenate(systems, axis=1)
    assert rank(linear) == 11
    # Eleven readings suffice, using only sharp addresses and two real sums.
    a, b = systems
    launches = [a[:, j, j] for j in range(5)] + [b[:, j, j] for j in range(4)]
    for j in (1, 2):
        launches.append((a[:, 0, 0] + a[:, 0, j] + a[:, j, 0] + a[:, j, j]) / 2)
    assert rank(np.stack(launches, axis=1)) == 11
    for weights in np.eye(5):
        solution = np.r_[weights, 0, weights, 0, np.diff(weights)]
        assert not np.tensordot(solution, linear, axes=1).any()


def test_energy_transfer_and_false_positive():
    # Each row gives q and the odd on the active inner pair. B runs in
    # physical holder order. Compare arbitrary coefficients algebraically.
    ell = np.array([0, 1, 1, 0, 0])
    r = ell[::-1]
    left = np.r_[2 * ell, 0, 2 * ell, 1]
    right = np.r_[2 * r, 1, 2 * r, 0]
    target6 = np.tile(np.r_[ell + r, 1], 2) * 2
    pulse_a = np.r_[np.zeros(11), -1]
    pulse_b = np.r_[np.zeros(5), -1, np.zeros(6)]
    assert np.array_equal(target6, left + right - pulse_a - pulse_b)
    opening4 = np.r_[0, 0, 0, 2, 2, -3, 2, 2, 0, 0, 0, -3]
    assert left @ opening4 == right @ opening4 == 1
    assert target6 @ opening4 == -4
