"""Enclose the c5 contrast for any native completion of the meter patch."""

from fractions import Fraction as Q
from math import isqrt

import numpy as np


def moments(p, C, g):
    assert p["complete"] and p["corners"][g] == 6
    for j in np.flatnonzero(C[:, g]):
        assert min(p["left"][j], p["right"][j]) >= 0
    # All walks back to g of length <= 3 stay within g and its neighbours.
    gram = C.T @ C
    w = [Q(int(x) * 6, k) for x, k in zip(gram[g], p["corners"], strict=True)]
    y = [Q(int(x)) for x in gram[g]]
    u = np.asarray(w, dtype=object)
    return Q(1), y[g], u @ y, u @ gram.astype(object) @ u


def root(x):
    assert x >= 0
    d = 10**20
    n = isqrt(int(x * d**2))
    return Q(n, d), Q(n + 1, d)


def f(x):
    return root(x / (1 - x / 36))


def decimal_limit(x, upper):
    # Outward rounding of exp(-x) from the alternating series at 16 or 17.
    assert 0 < x < 1
    term = total = Q(1)
    for i in range(1, 17 if upper else 18):
        term *= -x / i
        total += term
    n = total * 10**12
    return int(n) + int(upper)


def certificate(p, C, g):
    one, m, s, t = moments(p, C, g)
    assert m == 6 and s > m**2
    # Gauss: the cubic matching f and f' at both nodes lies above f.
    u = (m * s - t) / (s - m**2)
    v = -s - m * u
    lo, hi = root(u**2 - 4 * v)
    a0, a1 = (-u - hi) / 2, (-u - lo) / 2
    b0, b1 = (-u + lo) / 2, (-u + hi) / 2
    assert 0 < a0 <= a1 < m < b0 <= b1 < 9
    w = (b0 - m) / (b0 - a0)  # lower bound on weight of the smaller node
    upper = w * f(a1)[1] + (1 - w) * f(b1)[1]
    # Lobatto: match both endpoints and touch at the one interior node.
    c = (9 * s - t) / (9 * m - s)
    wc = (9 * m - s) / (c * (9 - c))
    w9 = (s - c * m) / (9 * (9 - c))
    assert 0 < c < 9 and min(wc, w9, 1 - wc - w9) > 0
    lower = wc * f(c)[0] + w9 * f(Q(9))[0]
    assert 0 < lower < upper
    return dict(
        moments=list(map(str, (one, m, s, t))),
        gauss_linear=str(u),
        gauss_constant=str(v),
        lobatto_node=str(c),
        visibility_trillionths=[
            decimal_limit(upper / 8, False),
            decimal_limit(lower / 8, True),
        ],
    )
