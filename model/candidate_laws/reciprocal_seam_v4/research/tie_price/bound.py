"""Finite ordered-position check of the infinite-line price inequalities."""

from itertools import combinations

import numpy as np


def hybrid_row(y, k):
    """Row of F_k. Shift the left prefix. Act on complete suffix cells."""
    start = 2 * (k // 2)
    rows = {frozenset(x - (x < k) for x in y): 1 + 0j}
    for a in range(start, max(y) + 1, 2):
        new = {}
        for word, z in rows.items():
            if (a in word) == (a + 1 in word):
                new[word] = z
            else:
                new[word] = z / (1 + 1j)
                new[word ^ {a, a + 1}] = z * 1j / (1 + 1j)
        rows = new
    return rows


def density_matrix(xs, s):
    """Compress the full line charge to xs. Keep terms crossing the boundary."""
    positions = {x: k for k, x in enumerate(xs)}
    q = np.zeros((len(xs), len(xs)), complex)
    sign = (-1) ** s
    terms = (
        ((), 3),
        ((0,), -1),
        ((1,), -1),
        ((0, 1, 0), -1),
        ((0, 1), 1j * sign),
        ((1, 0), -1j * sign),
    )
    for row, x in enumerate(xs):
        starts = {a - i for a in x for i in range(3) if (a - i) % 2 == s}
        for j in starts:
            for steps, factor in terms:
                word = x
                for a in steps:
                    edge = {j + a, j + a + 1}
                    if len(word & edge) == 1:
                        word = word ^ edge
                if word in positions:
                    q[row, positions[word]] += factor
    return q


def check_sector(length, n):
    """All amplitudes, including complex superpositions on all n-tag words."""
    if length % 2 or not 1 <= n <= length:
        raise ValueError("Use a nonempty sector on complete cells")
    xs = [frozenset(x) for x in combinations(range(length), n)]
    ys = [frozenset(y) for y in combinations(range(length + 1), n)]
    address = {x: k for k, x in enumerate(xs)}
    f = np.zeros((length + 2, len(ys), len(xs)), complex)
    for row, y in enumerate(ys):
        for k in range(length + 2):
            for x, z in hybrid_row(y, k).items():
                if x in address:
                    f[k, row, address[x]] += z
        for k in range(length + 1):
            if k not in y:
                np.testing.assert_array_equal(f[k, row], f[k + 1, row])
        shifted = frozenset(x - 1 for x in y)
        np.testing.assert_array_equal(f[-1, row], [shifted == x for x in xs])
    one = np.eye(len(xs))
    np.testing.assert_allclose(f[0].conj().T @ f[0], one, atol=1e-14)
    np.testing.assert_allclose(f[-1].conj().T @ f[-1], one, atol=1e-14)
    increments = np.diff(f, axis=0).reshape(-1, len(xs))
    line = density_matrix(xs, 1)
    np.testing.assert_allclose(2 * increments.conj().T @ increments, line, atol=1e-14)
    reflected = [address[frozenset(length - 1 - j for j in x)] for x in xs]
    np.testing.assert_array_equal(
        line[np.ix_(reflected, reflected)], density_matrix(xs, 0)
    )
    change = f[-1] - f[0]
    slack = n * line / 2 - change.conj().T @ change
    assert np.linalg.eigvalsh(slack).min() > -1e-12
    return len(xs)


def audit_line(length):
    words = sum(check_sector(length, n) for n in range(1, length + 1))
    return dict(
        sites=length,
        sectors=length,
        words=words,
        gram_identity=True,
        positive_slack=True,
    )
