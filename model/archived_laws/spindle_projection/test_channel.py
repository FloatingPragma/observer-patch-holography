"""Test the memory bounds independently of all scored responses."""

import numpy as np
from . import channel, scores


def unit(rng, n, d):
    v = rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def test_positive_trace():
    a = np.diag([-4.0, 1.0, 2.0, 3.0])
    np.testing.assert_allclose(
        channel.positive_trace(a), np.diag([0, 1 / 3, 4 / 3, 7 / 3])
    )


def test_measure_and_prepare():
    rng = np.random.default_rng(108)
    n = 192
    q = unit(rng, n, 5)
    v = unit(rng, n, 4)
    words = v[:, [0, 1, 2, 0, 3]].copy()
    words[:, [0, 3]] /= np.sqrt(2)
    words[:, 3] *= -1j
    p = abs((words * q.conj()).sum(axis=1)) ** 2
    w, cap = channel.weights(words, q, p)
    for _ in range(10):
        b, _ = np.linalg.qr(unit(rng, 9, 4))
        out = unit(rng, 9, 5)
        assignment = abs(v @ b.conj().T) ** 2
        np.testing.assert_allclose(assignment.sum(axis=1), 1)
        measured = (assignment * abs(q.conj() @ out.T) ** 2).sum(axis=1)
        assert w @ measured <= cap + 1e-10
    # Recompute the certificate using explicit product vectors.
    direct = np.zeros((20, 20), complex)
    for a, h, k in zip(w, v, q, strict=True):
        direct += a * np.kron(
            np.outer(h, h.conj()), np.outer(k, k.conj()) - np.eye(5) / 5
        )
    np.testing.assert_allclose(
        cap, w.sum() / 5 + 4 * np.linalg.eigvalsh(direct)[-1], atol=1e-12
    )


def test_fixed_state_and_free_phase():
    rng = np.random.default_rng(701)
    n = 400
    q = unit(rng, n, 5)
    groups = np.arange(n) % 2
    replacements = unit(rng, 2, 5)[groups]
    p = abs((q.conj() * replacements).sum(axis=1)) ** 2
    result = scores.envelope(p, q, p, groups)
    assert abs(result["projected"]) < 1e-10
    coeff = unit(rng, n, 3) / np.sqrt(3)
    v = coeff * np.exp(-1j * np.array([0, np.pi / 6, 1.3]))
    v[:, 2] *= np.where(groups, 1j, -1.0)
    y = abs(v.sum(axis=1)) ** 2
    d = channel.internal(coeff, y, groups, "spindle")
    np.testing.assert_allclose(d["observed"], d["predicted"], atol=1e-11)
    assert channel.internal(coeff, y, groups, "loom")["retained"] == [
        [0.0, np.sqrt(0.5)]
    ]
