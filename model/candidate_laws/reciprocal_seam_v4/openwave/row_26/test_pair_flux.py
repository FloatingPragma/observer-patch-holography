"""Local score versus the Wronskian, both visit orders and endpoint waits."""

import numpy as np
import pytest

from . import mechanical_wall as wall, six_radii as six, stress_balance


def sides(n, h):
    eye = np.eye(n)
    d = np.diff(eye, axis=0)
    p = d[:, :, None] * d[:, None, :] / 2
    turns = eye - (1 + 1j) * p
    gate = eye - (1 + 1j) * p[h::2].sum(axis=0)
    q = [2 * p[0]]
    for j in range(1, n - 1):
        a = j - (j - h) % 2
        b = 2 * j - 1 - a
        q.append(p[a] + 2 * turns[a].conj().T @ p[b] @ turns[a])
    q = np.array(q + [2 * p[-1]], complex)
    current = stress_balance.step(q, p, h)[1]
    return gate, q, current


def outer(x, y):
    return x[:, :, None].conj() * y[:, None, :]


def herm(x):
    return (x + x.conj().swapaxes(-2, -1)) / 2


def padding(x):
    zero = np.zeros_like(x[:1])
    return np.concatenate([zero, x, zero])


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6, 13])
@pytest.mark.parametrize("h", [0, 1])
def test_every_marker_coherence(n, h):
    # All operators have dyadic Gaussian entries after eliminating sqrt(2) phases.
    x, q, j = sides(n, h)
    y, r, k = sides(n, 1 - h)
    u = np.eye(n)
    v = x
    prev = y.conj().T
    nxt = y @ x

    def at_next(z):
        return x.conj().T @ z @ x

    r, k = map(at_next, (r, k))
    np.testing.assert_array_equal(
        q.sum(axis=0), 2 * u - (1 - 1j) * nxt - (1 + 1j) * nxt.conj().T
    )
    # Wronskian at this edge, and flux across a spatial link at the next stop.
    rho = herm((1 + 1j) * outer(v, v - prev) - (1 - 1j) * outer(u, nxt - u))
    flow = padding(herm(outer(v[:-1], (nxt - u)[1:]) - outer(v[1:], (nxt - u)[:-1])))
    pop = outer(u, u) + outer(v, v)
    later = outer(v, v) + outer(nxt, nxt)
    improver = (j + padding(np.diff(pop, axis=0))) / 2
    after = (k + padding(np.diff(later, axis=0))) / 2
    np.testing.assert_array_equal(rho, q - np.diff(improver, axis=0))
    np.testing.assert_array_equal(flow, j + after - improver)


def test_named_arms():
    for _, rho in six.launches():
        for op, h in ((six.A, 1), (six.B, 0)):
            later = op @ rho @ op.conj().T
            q, j, *_ = six.scores(rho, h)
            r, *_ = six.scores(later, 1 - h)
            np.testing.assert_allclose(q, r, atol=1e-13, rtol=0)
            np.testing.assert_allclose(j, 0, atol=1e-13)
            np.testing.assert_allclose(np.diag(rho + later), 1 / 3, atol=1e-13, rtol=0)


def test_independent_boundary_reports():
    # B origin. Prepare a marker on 288 or 291, in either case coherently.
    pure = np.zeros((729, 1), complex)
    pure[[243, 81], 0] = np.array([3 - 1j, 3 + 1j]) / np.sqrt(20)
    reference = pure.copy()
    reference[0] = 1
    reference /= np.sqrt(2)
    fringe, match, pop = [], [], []
    for count, seq in enumerate(
        [(), wall.B, wall.B + wall.A, wall.B + wall.A + wall.B]
    ):
        x = wall.turn(reference, seq).reshape(3, -1)
        fringe.append([np.linalg.norm(x[0] + a * x[1]) ** 2 / 2 for a in (1, -1j)])
        if count in (1, 2):
            y = wall.turn(pure, seq)
            match.append(wall.SAME[0] @ wall.terminal(y))
            pop.append((wall.WORDS[:2] == 1) @ abs(y[:, 0]) ** 2)
    np.testing.assert_allclose(match, [0.45, 0.45], atol=1e-13)
    np.testing.assert_allclose(pop, [[0.2, 0.8], [0.2, 0.4]], atol=1e-13)
    q = 2 * (1 - 2 * np.array(match))
    rho = q.mean() + np.sum(np.asarray(pop) @ [1, -1]) / 2
    # Direct temporal calculation uses 288 alone, on four separate stops.
    z = (
        (2 * np.array(fringe) - 1)
        @ np.array([1, 1j])
        * np.exp(-1j * np.pi * np.arange(4) / 4)
    )
    np.testing.assert_allclose(
        (2 * np.array(fringe) - 1) @ np.array([1, 1j]),
        np.array([3 - 1j, 2, 2, 3 - 1j]) / np.sqrt(20),
        atol=1e-13,
        rtol=0,
    )
    a = np.exp(1j * np.pi / 4)
    w = a * z[2:] - a.conjugate() * z[:2]
    direct = -np.sqrt(2) * (z[1].conj() * w[1] - z[2].conj() * w[0]).real
    np.testing.assert_allclose([direct, rho], [-0.2, -0.2], atol=1e-13)
