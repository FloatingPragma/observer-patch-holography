"""Read all six A-origin scores from fresh copies stopped at 0, 1 and 3."""

from itertools import permutations

import numpy as np

from . import one_visit, six_radii as s


def recover(x, y, z):
    """Accept either five odd probabilities or five operator rows per stop."""
    q = []
    for a, b, c in ((x, y, z), (x[::-1], y[::-1], z[::-1])):
        q.append(
            [
                2 * a[0],
                a[1] + 2 * b[0],
                a[1] - a[3] + b[2] - b[4] + c[3] + 2 * c[4],
            ]
        )

    def d(v):
        return v[0] + v[4]

    total = 2 * d(x) + x[1] + x[3] + d(y) + 2 * y[2] + z[1] + z[3] + 2 * d(z)
    return np.array(q[0] + q[1][::-1]), total


def test_three_stops_operator():
    # Work in the permutation algebra itself. The coefficient identities
    # therefore hold on all 729 words, including arbitrary coherences.
    basis = list(permutations(range(6)))
    index = {p: j for j, p in enumerate(basis)}
    p = np.zeros((5, len(basis)), complex)
    left, right = [], []
    for j in range(5):
        t = list(range(6))
        t[j], t[j + 1] = t[j + 1], t[j]
        p[j, 0], p[j, index[tuple(t)]] = 0.5, -0.5
        left.append([index[tuple(t[k] for k in w)] for w in basis])
        right.append([index[tuple(w[k] for k in t)] for w in basis])

    def pull(v, order):
        # T* V T = (V + S V S + i(V S - S V))/2. Each side is a
        # permutation of coefficients. At most seven turns give denominator
        # 256 and coefficient one-norm at most 128, exact in binary64.
        for j in reversed(order):
            sv, vs = v[..., left[j]], v[..., right[j]]
            v = (v + sv[..., right[j]] + 1j * (vs - sv)) / 2
        return v

    direct = [2 * p[0]]
    for active, idle in [(1, 0), (1, 2), (3, 2), (3, 4)]:
        direct.append(p[active] + 2 * pull(p[idle], [active]))
    direct.append(2 * p[4])
    a, b = [1, 3], [0, 2, 4]
    q, total = recover(p, pull(p, a), pull(p, a + b + a))
    np.testing.assert_array_equal(q, direct)
    np.testing.assert_array_equal(total, sum(direct))


def test_marker_phase():
    # Full common-basis outcomes at each terminal stop. The input has norm
    # sqrt(2) so every probability is divided by two before pooling.
    same = np.diff(np.indices((3,) * 6).reshape(6, -1), axis=0) == 0
    for sign in (1, -1):
        v = s.EYE[1] + sign * 1j * s.EYE[3]
        w = np.zeros(729, complex)
        w[3 ** np.arange(5, -1, -1)] = v
        stops = []
        for layers in ([], [1, 3], [1, 3, 0, 2, 4, 1, 3]):
            x = w.copy()
            for j in layers:
                x = (x + 1j * x[s.SWAP[j]]) / (1 + 1j)
            hits = np.zeros(5)
            for basis in one_visit.bases():
                y = x
                for _ in range(6):
                    y = (basis.conj().T @ y.reshape(3, -1)).T
                hits += same @ (abs(y.ravel()) ** 2 / 8)
            stops.append(1 - 2 * hits)
        q, total = recover(*stops)
        expected = [
            [8, 8, 8, 8, 0],
            [4, 8, 8 - 8 * sign, 8, 4],
            [5, 10, 4, 2, 9] if sign == 1 else [1, 2, 8, 10, 13],
        ]
        tol = 1e-14
        np.testing.assert_allclose(stops, np.array(expected) / 32, atol=tol, rtol=0)
        direct = s.scores(np.outer(v, v.conj()) / 2)[0]
        np.testing.assert_allclose(q, direct, atol=7 * tol, rtol=0)
        assert direct.sum() == 3 - sign / 2
        assert abs(total - direct.sum()) < 16 * tol
