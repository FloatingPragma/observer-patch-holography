"""Simultaneous private settings, two trits and both final records."""

from fractions import Fraction as Q
from itertools import product
from math import pi, sqrt

import numpy as np

from . import weak_clock as w


def rotation(i, j, angle):
    ids = np.arange(81).reshape((3,) * 4).swapaxes(i, j).ravel()
    return np.cos(angle) * np.eye(81) + 1j * np.sin(angle) * np.eye(81)[ids]


def effects(angle, send, read):
    """Each plus outcome on the full apparatus, then marginalize both trits."""
    u = rotation(0, 1, angle)
    weights = np.indices((3,) * 4).reshape(4, 81)
    hit = [
        (1 + v * w.Z[labels]) / 2 for v, labels in zip(read, weights[:2], strict=True)
    ]
    raw = np.zeros((2, 9, 9, 9), dtype=complex)
    for x, y in product(w.SIGNS, repeat=2):
        a = rotation(0, 2, x * np.arcsin(np.sqrt(send[0])))
        b = rotation(1, 3, y * np.arcsin(np.sqrt(send[1])))
        full = u @ a @ b
        for j, p in enumerate(hit):
            z = full.conj().T @ (p[:, None] * full)
            raw[j] += np.einsum("itkt->tik", z.reshape((9,) * 4)) / 4
    table = {}
    for x, y in product(w.SIGNS, repeat=2):
        probs = np.kron(1 + x * w.Z, 1 + y * w.Z) / 9
        table[x, y] = np.einsum("t,jtik->jik", probs, raw)
    # Rows are senders, columns are readers. Check even conditional on the
    # other sign. The table still describes one simultaneous experiment.
    result = np.empty((2, 2))
    p = np.sin(angle) ** 2
    for i, j in product(range(2), repeat=2):
        expected = 2 * send[i] * read[j] * (p if i != j else 1 - p) / 3
        values = []
        for other in w.SIGNS:
            a, b = [
                table[(tag, other) if i == 0 else (other, tag)][j] for tag in w.SIGNS
            ]
            np.testing.assert_allclose(b - a, expected * np.eye(9), rtol=0, atol=2e-15)
            values.append(np.trace(b - a).real / 9)
        result[i, j] = sum(values) / 2
    return result


def infer(d):
    cross = sqrt(abs(d[0, 1] * d[1, 0]))
    same = sqrt(abs(d[0, 0] * d[1, 1]))
    return cross / (cross + same)


def test_simultaneous_and_held():
    send = w.ETA * np.array([1, 0.5])
    read = w.NU * np.array([1, 0.25])
    for angle, p, table in (
        (0, 0, [[2, 0], [0, 0.25]]),
        (pi / 6, 0.25, [[1.5, 0.125], [0.25, 0.1875]]),
        (pi / 4, 0.5, [[1, 0.25], [0.5, 0.125]]),
        (-pi / 4, 0.5, [[1, 0.25], [0.5, 0.125]]),
    ):
        d = effects(angle, send, read)
        np.testing.assert_allclose(d * 393216, table, rtol=0, atol=1e-9)
        assert abs(infer(d) - p) < 2e-9


def test_correlated_drift():
    b = 3 - sqrt(8)
    v = np.array([1.0, b])
    weak = [effects(pi / 6, w.ETA * u, w.NU * u[::-1]) for u in [v, v[::-1]]]
    nominal = effects(pi / 4, w.ETA * 1.5 * b * np.ones(2), w.NU * np.ones(2))
    for arm in weak:
        assert abs(infer(arm) - 0.25) < 2e-9
    pooled = sum(weak) / 2
    np.testing.assert_allclose(pooled, nominal, atol=3e-15, rtol=0)
    assert abs(infer(pooled) - 0.5) < 2e-9


def test_readout_budget():
    err = Q(1, 80)
    assert Q(1, 16) / 5 == err
    low, high = Q(2, 3), Q(3, 2)
    assert err / (Q(1, 4) - err) == Q(1, 19)

    def rate(odds):
        return odds / (1 + odds)

    assert [rate(t / 3) for t in [low, high]] == [Q(2, 11), Q(1, 3)]
    assert [rate(t) for t in [low, high]] == [Q(2, 5), Q(3, 5)]
