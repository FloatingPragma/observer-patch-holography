"""Finite calibration and failure of a commuting deformation at second order."""

import json
from itertools import permutations

import numpy as np
from . import folded_action as m
from .history_check import compare
from .test_stress_balance import chain
from .test_contact_clock import native


def determinant(a):
    # Leibniz formula on small integer minors, no tolerance.
    assert np.array_equal(a, a.astype(int))
    z = 0
    for p in permutations(range(len(a))):
        term = 1
        for j, k in enumerate(p):
            term *= int(a[j, k]) * (-1) ** sum(i > k for i in p[:j])
        z += term
    return z


def test_weights_and_curvature():
    f, op = m.scan()
    v = m.calibrations()
    w = np.array([2, 1, 2, 3, 1, 2, 2])
    h = m.curvature(op, w)
    which = np.concatenate((op, h[None]))
    rows = 64 * m.means(v, f.conj().T @ which @ f - which)
    assert determinant(rows[:6, :6]) == -46137344
    assert np.array_equal(rows[:, :7] @ w, np.zeros(7))
    assert determinant(rows[:, [0, 1, 2, 3, 4, 5, 7]]) == -738197504
    left = np.array([-9, -6, -4, -7, 6, 16, 22])
    assert (left @ rows).tolist() == [0] * 7 + [352]
    # The best cancellation on the first six misses 1/4 on the seventh.
    residual = rows[:, 7] + rows[:, :6] @ [-2, -3, -2, -4, -2, -2]
    assert residual.tolist() == [0] * 6 + [16]


def test_whole_colour_space():
    f, op = m.scan()
    a, b = native()
    assert abs(f - b @ a / (a[0, 0] * b[0, 0])).max() < 1e-12
    q = np.einsum("i,ijk->jk", [2, 1, 2, 3, 1, 2, 2], op)
    assert np.array_equal(f.conj().T @ q @ f, q)
    assert np.array_equal(q, next(chain(5, 3))[1][0].sum(axis=0))


def test_reading():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        ("repeat", "repeats", "score", "control_missing_end", "second_drift"),
    )
    assert data["slope_weights"] == [2, 1, 2, 3, 1, 2, 2]
    r = np.asarray(data["repeat"]) / m.UNIT
    a = 4 * (r[0] - r[1])
    assert np.max(abs(a @ data["slope_weights"])) < 1e-8
    assert np.linalg.norm(np.linalg.inv(a[:6, :6]), np.inf) < 26
    assert data["control_missing_end"][2] == -3 * m.UNIT // 8


def test_second_order_by_ordered_amplitudes():
    # Rebuild chronological partial exchanges on the five marker positions.
    v = m.calibrations()[:, 3 ** np.arange(4, -1, -1)]
    eye = np.eye(5)

    def loop(x):
        g = eye
        for j, active, w, c in zip(
            m.LINKS,
            m.TURN,
            [2, 1, 2, 3, 1, 2, 2],
            [-2, -3, -2, -4, -2, -2, 0],
            strict=True,
        ):
            d = eye[j] - eye[j - 1]
            t = np.pi * active / 2 + w * x + c * x * x / 2
            g = (eye + (np.exp(-1j * t) - 1) * np.outer(d, d) / 2) @ g
        return g

    h = 0.0001
    f = loop(0)
    second = 1j * f.conj().T @ (loop(h) + loop(-h) - 2 * f) / (h * h)
    actual = m.means(v, (f.conj().T @ second @ f - second)[None])[:, 0]
    assert np.max(abs(actual - np.r_[np.zeros(6), 0.25])) < 1e-5
