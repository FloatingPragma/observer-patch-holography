"""Charge moments and companion subtraction on one observer interface."""

from fractions import Fraction as F
from itertools import combinations, product
import numpy as np

from .network import require

PAIRS = list(combinations(range(9), 2))
UNIT = 10**8


def reduced(x, up=False):
    """Outward decimal grid, returned as integers."""
    return int(-((-x) * UNIT // 1) if up else x * UNIT // 1)


def interval(bounds):
    return [reduced(bounds[0]), reduced(bounds[1], True)]


def words(sector, weights):
    for *slots, minority in product(range(3), repeat=4):
        q = [1] * 9
        for j, k in enumerate(slots):
            q[3 * j + k] = -3 * int((j == minority) == sector)
        require(sum(q) == 3 * sector, "inventory")
        yield F(weights[minority], 27 * sum(weights)), q


def moments(weights=(1, 4, 1)):
    means = []
    products = []
    for s in range(2):
        M = np.full((9, 9), F())
        b = np.full(9, F())
        for w, v in words(s, weights):
            M += np.outer(v, v) * F(w, 9)
            b += np.array(v) * F(w, 3)
        require(sum(b) == s and sum(map(sum, M)) == s, "moments")
        means.append(b)
        products.append(M)
    return means, products


def mixed(M, R):
    return -sum(M[i, j] * R[i, j] for i, j in PAIRS) / 2


def outer(mu, probes):
    return sum(x * r for x, r in zip(mu, probes, strict=True)) / 2


def range_mixed(M, a, b):
    lo = hi = F()
    for i, j in PAIRS:
        x, y = sorted((-M[i, j] * a[i, j] / 2, -M[i, j] * b[i, j] / 2))
        lo += x
        hi += y
    return lo, hi


def universal():
    """Only subcubic enrolment and a connected middle triple are used."""
    _, (N, P) = moments()
    coeffs = {(i, j): (P[i, j] - N[i, j]) / 2 for i, j in PAIRS}
    pos = sum(v for v in coeffs.values() if v > 0)
    neg = {k: v for k, v in coeffs.items() if v < 0}
    require(
        pos == F(11, 18) and neg == {k: -F(1, 27) for k in combinations((3, 4, 5), 2)},
        "universal coefficients",
    )
    return pos / 2 - F(4, 27)


def pieces(M, pivots):
    """Exact symmetric elimination on three pilot directions then the axes."""

    Z = M.copy()
    result = []
    for x in pivots + np.eye(len(M), dtype=int).tolist():
        a = Z @ x
        d = a @ x
        if not d:
            require(not any(a), "isotropic pivot")
            continue
        Z -= np.outer(a, a) / d
        result.append((a, d))
    require(not Z.any(), "exhausted")
    return result


SAME = [
    [1, 2, 2, 3, 3, 3, 3, 3, 3],
    [0, -1, -2, -1, -3, -3, 0, 0, 2],
    [0, 0, 0, 0, 1, 3, 0, 0, 0],
]
CROSS = [
    [
        [-2, -3, -4, -4, -5, -5, -5, -5, -5, -4],
        [0, 2, 5, 2, 4, 4, 0, 0, -1, 1],
        [0, 0, 0, 1, 2, 5, 0, 0, 0, 0],
        [-4, -2, -1, 0, -1, -2, 2, 2, 5, -2],
        [-3, -3, -1, 0, -1, -1, 3, 3, 5, -5],
        [-3, 1, -2, 2, 3, 5, 1, 1, 0, 0],
    ],
    [[1, 2, 2, 3, 3, 3, 3, 3, 3, 3]],
]


def certificate(M, low, high, pivots=SAME):
    """One unknown grounded response used on both preparations."""
    lo = hi = F()
    for x, d in pieces(M, pivots):
        a, b = x @ low @ x, x @ high @ x
        require(0 <= a <= b, "grounded prices")
        lo += min(a / d, b / d) / 2
        hi += max(a / d, b / d) / 2
    return lo, hi
