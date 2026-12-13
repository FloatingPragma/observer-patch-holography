"""Exact local-channel projection and independent signs across the release."""

import json
from pathlib import Path

import numpy as np

from . import ball_duration as m
from ...runner import check

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), DOC)
    assert DOC["stress"] is DOC["proper_radius"] is None
    for field in ("total", "success", "affine"):
        assert abs(DOC["plus"][field] - DOC["minus"][field]) < 1e-13
    x = np.array(DOC["plus"]["odd_per_attempt"])
    y = np.array(DOC["minus"]["odd_per_attempt"])
    np.testing.assert_allclose(
        (x + y) / 2, DOC["marked_odd_per_attempt"], rtol=0, atol=1e-13
    )
    weights = 1 - ((np.arange(1, 10) - 5) / 4) ** 2
    np.testing.assert_allclose(
        np.asarray(DOC["even_odd_control"])[:, 1], weights, rtol=0, atol=1e-14
    )
    for key in ("plus", "minus"):
        r = DOC[key]
        assert abs(r["success"] - 0.75) < 1e-13
        assert abs(r["total"] - m.d.G / 2) < 1e-13
        np.testing.assert_allclose(
            r["accepted_per_attempt"],
            np.array(r["odd_per_attempt"]) * weights,
            rtol=0,
            atol=1e-13,
        )
    assert abs(DOC["weighted_difference"] + m.d.G / 160) < 1e-13
    assert abs(x[4]) < 1e-13 and abs(y[4] - 0.1) < 1e-13
    assert 18 * m.d.G * 1e-4 < m.d.G / 160


def test_projection_exactly():
    # Gaussian integers as two real blocks. Python integers avoid overflow.
    n = 10
    e = np.eye(n, dtype=object)
    x, y = e.copy(), e.copy()
    for i in range(n - 1):
        p = x if i % 2 == 0 else y
        p[[i, i + 1]] = p[[i + 1, i]]
    identity = np.eye(2 * n, dtype=object)
    imag = np.kron(np.array([[0, -1], [1, 0]], dtype=object), e)

    def real(t):
        return np.kron(np.eye(2, dtype=object), t)

    def turn2(t):
        return identity + real(t) + imag @ (real(t) - identity)

    a = turn2(x)
    u = turn2(y) @ a
    f = 4 * identity + imag @ u
    q = 8 * identity - (identity - imag) @ u - (identity + imag) @ u.T
    # a=2A, u=4U, f=8F, q=4Q.  The trace of the real representation
    # is twice the real part. Include the i-multiple for the imaginary test.
    basis = [np.linalg.matrix_power(u, k) for k in range(n)]
    cycle = real(y @ x)
    answer = []
    for j in range(1, n):
        r = np.linalg.matrix_power(cycle, j)
        h = real(np.outer(e[j] - e[j - 1], e[j] - e[j - 1]))
        d8 = 4 * h if j % 2 else a.T @ h @ a
        # Exact candidate Q (2I - R^j - R^-j)/(32n) in units of g.
        candidate = q @ (2 * identity - r - r.T)
        assert np.array_equal(candidate, candidate.T)
        assert np.array_equal(candidate @ u, u @ candidate)
        residual = n * f.T @ d8 @ f - 16 * candidate
        for word in basis:
            assert (residual * word).sum() == 0
            assert (residual * (imag @ word)).sum() == 0
        answer.append(2 * candidate[0, n - 1])
    assert answer == [0, 0, 0, 16, -32, 16, 0, 0, 0]
    np.testing.assert_allclose(
        np.array(answer, dtype=float) * m.d.G / (32 * n),
        DOC["duration_difference_per_link"],
        rtol=0,
        atol=1e-13,
    )
