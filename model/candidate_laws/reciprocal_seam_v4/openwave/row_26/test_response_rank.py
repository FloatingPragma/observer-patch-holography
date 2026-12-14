"""A modular certificate on the exact tracial colour probabilities."""

import itertools
import numpy as np

P = 65537
ROOT = 256


def sectors():
    # One representative per permutation class of colour populations.
    words = np.array(list(itertools.product(range(3), repeat=6)))
    cnt = (words[:, :, None] == np.arange(3)).sum(axis=1)
    for pop in sorted(set(map(tuple, cnt))):
        if tuple(sorted(pop)) != pop:
            continue
        w = words[(cnt == pop).all(axis=1)]
        index = {tuple(a): i for i, a in enumerate(w)}

        def perm(j):
            order = list(range(6))
            order[j], order[j + 1] = order[j + 1], order[j]
            return np.array([index[tuple(row)] for row in w[:, order]])

        masks = 3 * (w[:, None, :] == np.arange(3)[None, :, None]) - 1
        yield (
            len(set(itertools.permutations(pop))),
            masks[:, :, :3] + masks[:, :, ::-1][:, :, :3],
            [perm(j) for j in [1, 3, 0, 2, 4]],
        )


def modular(count):
    # Each entry of the conjugate evolves by the opposite root of -1.
    hits = np.zeros((count, 3, 3), dtype=np.int64)
    inverse = pow(2, -1, P)
    a, b = ((1 + s * ROOT) * inverse % P for s in (-1, 1))
    assert ROOT * ROOT % P == P - 1
    for mult, axes, perms in sectors():
        m = len(axes)
        z = np.stack([np.eye(m, dtype=np.int64)] * 2)
        v = axes.reshape(m, 9)
        for n in range(count):
            w = z[0] * z[1] % P
            t = (v.T @ w @ v).reshape(3, 3, 3, 3).trace(axis1=0, axis2=2)
            hits[n] += mult * (t + t.T)
            if n + 1 == count:
                break
            for order in perms:
                z[0] = (z[0] * a + z[0, order] * b) % P
                z[1] = (z[1] * b + z[1, order] * a) % P
    return hits * pow(24 * 729, -1, P) % P


def gram(c, depth):
    lag = [0, 0, 0] + [x for n in range(1, depth + 1) for x in [n, n]]
    col = [0, 1, 2] + [0, 1] * depth
    n, j = np.asarray(lag), np.asarray(col)
    return (
        (c[n[:, None] + n, j[:, None], j] + c[abs(n[:, None] - n), j[:, None], j])
        * pow(2, -1, P)
    ) % P


def determinant(x):
    x = x.copy()
    d = 1
    for i in range(len(x)):
        pivots = np.flatnonzero(x[i:, i])
        if not len(pivots):
            return 0
        k = i + pivots[0]
        if k != i:
            x[[i, k]] = x[[k, i]]
            d = -d
        pivot = int(x[i, i])
        d = d * pivot % P
        scale = x[i + 1 :, i] * pow(pivot, -1, P) % P
        x[i + 1 :, i + 1 :] = (x[i + 1 :, i + 1 :] - scale[:, None] * x[i, i + 1 :]) % P
    return d


def test_exact_lower_bound():
    c = modular(591)
    # Check the centring and folding, including an independent positive-time response.
    ref = np.array(
        [
            8 * np.eye(3, dtype=np.int64),
            [[4, 3, 1], [3, 2, 3], [1, 3, 4]],
            [[2, 7, 7], [7, 4, 5], [7, 5, 4]],
        ]
    )
    assert np.array_equal((c[:2] * 8) % P, ref[:2])
    assert np.array_equal((c[2] * 16) % P, ref[2])
    assert determinant(gram(c, 4)) == 32124
    assert determinant(gram(c, 295)) == 39298
