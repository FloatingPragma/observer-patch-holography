"""All even gaps. Only dyadic coefficients, never the real read strength, are reduced."""

import numpy as np

from . import pulse_balance as p

s = p.c.s


def columns():
    assert p.budget() == [[-68, -78, -46], [-22, 39, -5]]
    u = p.c.visit(7)
    linear, quadratic = [], []
    for j in (0, 1):
        x = np.zeros((6, 6))
        x[j, 5 - j] = x[5 - j, j] = 1
        y = u @ x @ u.conj().T
        assert np.array_equal(y, y[::-1, ::-1])
        left, right, joint = [
            p.transient(y, mask, 1) - y for mask in [(0,), (1,), (0, 1)]
        ]
        linear.append(left + right)
        quadratic.append(joint - left - right)
    a, b = linear
    d, e = quadratic
    return np.array(
        [17 * a + 146 * b, 17 * d - 22 * a + 146 * e - 100 * b, -22 * d - 100 * e]
    )


def odd_scores():
    # A-origin q0−q5, q1−q4 and q2−q3.
    q = [2 * s.P[0]]
    for j in range(1, 5):
        k = j if j % 2 else j - 1
        q.append(s.P[k] + 2 * s.T[k].conj().T @ s.P[2 * j - 1 - k] @ s.T[k])
    q.append(2 * s.P[4])
    return np.array(q[:3]) - np.array(q[::-1][:3])


def residues(prime, period):
    # Integer real/imaginary pairs in Z[i]/(prime), including at 13 where
    # i²+1 splits. No cancellation by a Gaussian residue is used.
    def split(x, denominator):
        z = denominator * np.stack([x.real, x.imag])
        assert np.array_equal(z, z.astype(np.int64))
        return z.astype(np.int64) * pow(denominator, -1, prime) % prime

    def dot(x, y):
        a, b = x
        d, e = y
        return np.array([a @ d - b @ e, a @ e + b @ d]) % prime

    def propagate(g, w):
        r, t = g
        return dot(dot(g, w), np.array([r.T, -t.T]))

    score = split(odd_scores(), 4)
    sweep = split(s.B @ s.A, 4)
    start = propagate(split(s.B, 2), split(columns(), 128))
    w = start
    out = []
    for _ in range(period):
        traces = (
            np.trace(dot(score[:, :, None], w[:, None]), axis1=-2, axis2=-1) % prime
        )
        assert not traces[1].any()
        a, b, d = traces[0]
        r = np.cross([a, b, d], [b, d, a])
        out.append((r[:, 1] ** 2 - r[:, 0] * r[:, 2]) % prime)
        w = propagate(sweep, w)
    np.testing.assert_array_equal(w, start)
    return np.array(out)


def test_no_symmetric_profile():
    # One nonzero minor obstruction suffices, including when the third
    # score is discarded. The independent mod-11 check allows all pairs.
    y = residues(13, 28)
    np.testing.assert_array_equal(y[:, 0], [3, 8, 11, 10, 6, 2, 8] * 4)
    assert residues(11, 60).any(axis=1).all()


def test_first_return():
    # Read q4 on the next A origin. It cannot depend on the 01 instruments.
    for j in (0, 1):
        x = np.zeros((6, 6))
        x[j, 5 - j] = x[5 - j, j] = 1
        u = p.c.visit(7)
        for mask in [(), (0,), (1,), (0, 1)]:
            v = p.transient(u @ x @ u.conj().T, mask, 1)
            q = s.scores(s.B @ v @ s.B.conj().T, 1)[0]
            assert 128 * q[4] == [-10, -12][j]
