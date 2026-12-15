"""Exact endpoint tag effects in the five-holder colour permutation algebra."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from sympy import Matrix, Rational, diag

VISITS = (1, 0, 3, 2)


def close_wire(word, endpoint, remove):
    """Close input endpoint onto output remove. A closed colour loop weighs three."""
    source = word[remove]
    out = word[:remove] + word[remove + 1 :]
    indexes = {a: i for i, a in enumerate(sorted(set(word) - {endpoint}))}
    return tuple(indexes[source if a == endpoint else a] for a in out), (
        3 if source == endpoint else 1
    )


def matched(paths, site, n):
    # W=sum_i <i|U|i>, tracing from the output receiver to input sender.
    channels = defaultdict(lambda: [0, 0])
    for word, (a, b) in paths.items():
        key, factor = close_wire(word, site, 4 - site)
        channels[key][0] += factor * a
        channels[key][1] += factor * b
    terms = defaultdict(lambda: [0, 0])
    for left, (a, b) in channels.items():
        for right, (c, d) in channels.items():
            product = tuple(right[left.index(i)] for i in range(4))
            recv = 0 if site == 4 else 3
            key, factor = close_wire(product, recv, recv)
            terms[key][0] += factor * (a * c + b * d)
            terms[key][1] += factor * (a * d - b * c)
    # Coefficients on I, the three pair odds L R H, ordered Q, alternating A.
    i, left, right, h, pos, neg = (
        terms[p]
        for p in [(0, 1, 2), (1, 0, 2), (0, 2, 1), (2, 1, 0), (2, 0, 1), (1, 2, 0)]
    )
    assert i[1] == left[1] == right[1] == h[1] == 0
    assert pos == [neg[0], -neg[1]]
    alt = 6 * pos[0]
    q = 2 * pos[1]
    odd = [-2 * (x[0] + pos[0]) - q for x in (left, right, h)]
    row = [i[0] + left[0] + right[0] + h[0] + 2 * pos[0] + 9 * 2**n, *odd, q, alt]
    return tuple(F(x, 36 * 2**n) for x in row)


@lru_cache(maxsize=1)
def schedule():
    paths = {tuple(range(5)): (1, 0)}
    rows = {}
    for t in range(32):
        for site in (4, 0):
            if t == 0 or VISITS[(t - 1) % 4] == (0 if site == 4 else 3):
                rows[site, t] = matched(paths, site, t)
            else:
                rows[site, t] = rows[site, t - 1]
        j = VISITS[t % 4]
        p = defaultdict(lambda: [0, 0])
        for x, (a, b) in paths.items():
            y = x[:j] + (x[j + 1], x[j]) + x[j + 2 :]
            p[x][0] += a
            p[x][1] += b
            p[y][0] -= b
            p[y][1] += a
        paths = p
    return rows


STOPS = ((4, 6), (4, 10), (0, 11), (4, 14), (0, 15), (4, 18), (0, 19))
BASE = Rational(1, 3)


def operator(stops=STOPS):
    return Matrix([schedule()[s, t] for s, t in stops])


def centred(stops=STOPS):
    m = operator(stops)
    m[:, 0] -= Matrix.ones(m.rows, 1) * BASE
    return m


@lru_cache(maxsize=1)
def link():
    """Reconstruct the same positive number in the two detector units."""
    m = centred()
    right = diag(*[int(s == 4) for s, _ in STOPS])
    (v,) = m.T.nullspace()
    v /= v[4]
    common = v.T * (Matrix.eye(m.rows) - right) * m
    return v, common


def reconstruct(early):
    """Seven baseline-subtracted readings. One unknown gain per sender."""
    x = Matrix(early)
    v, _ = link()
    shared = {
        s: sum(
            (1 if s == 0 else -1) * x[j] * v[j]
            for j, (a, _) in enumerate(STOPS)
            if a == s
        )
        for s in (0, 4)
    }
    if any(t <= 0 for t in shared.values()):
        raise ValueError("the two positive calibrations were not resolved")
    y = Matrix([x[i] / shared[s] for i, (s, _) in enumerate(STOPS)])
    m = centred()
    # Remove the redundant row with largest absolute dependency coefficient.
    m.row_del(4)
    y.row_del(4)
    vector = m.inv() * y
    if vector[0] <= 0:
        raise ValueError("unresolved normalization")
    return vector / vector[0], {s: g * vector[0] for s, g in shared.items()}
