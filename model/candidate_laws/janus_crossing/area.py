"""Area through sixth order at fixed statistical volume for a survey of complete books."""

from fractions import Fraction as Q
from itertools import product

import numpy as np


def weights(counts):
    return tuple(Q(n, 80) for n in counts)


def scalar(w, z):
    """Scalar curvature on the line of fair authors."""
    f, a, b, c = w
    k = f * (f + a + b)
    d = k + a * b * (1 - z * z)
    if not f or not d:
        raise ValueError("This formula needs a full pair class")
    return (3 * f * f * d - 4 * k * a * b * z * z) / (2 * (f + c) * d * d)


def outcomes(w):
    f, *others = w
    for x, y in product((-1, 1), repeat=2):
        yield (x, y, x * y), f / 4
    for i, weight in enumerate(others):
        for sign in (-1, 1):
            yield tuple(sign * int(j == i) for j in range(3)), weight / 2


def expansion(w, z, direction):
    """R through second order in a straight displacement from (0,0,z)."""
    # Each outcome has probability weight * (1 + v.point). Entries below
    # are Taylor coefficients, with the factorial divided out.
    g = np.zeros((3, 3, 3), dtype=object)
    t = np.zeros((3, 3, 3, 3), dtype=object)
    for v, weight in outcomes(w):
        p = 1 + z * v[2]
        ratio = -sum(x * y for x, y in zip(v, direction, strict=True)) / p
        for n in range(3):
            factor = weight * (1, ratio, ratio * ratio)[n] / p
            for i, j in product(range(3), repeat=2):
                value = factor * v[i] * v[j]
                g[n, i, j] += value
                for k in range(3):
                    t[n, k, i, j] -= (n + 1) * value * v[k] / p

    # Invert the x,y block and z component at the base point.
    xx, xy, yy = g[0, 0, 0], g[0, 0, 1], g[0, 1, 1]
    det = xx * yy - xy**2
    inv = [
        np.array(
            [
                [yy / det, -xy / det, 0],
                [-xy / det, xx / det, 0],
                [0, 0, 1 / g[0, 2, 2]],
            ],
            dtype=object,
        )
    ]
    for n in (1, 2):
        inv.append(-inv[0] @ sum(g[i] @ inv[n - i] for i in range(1, n + 1)))

    # C_j = inverse metric times its j-th derivative. Contract the cubic
    # norm and the squared trace separately in the Hessian curvature formula.
    raised = [sum(inv[i] @ t[n - i] for i in range(n + 1)) for n in range(3)]

    def term(n):
        answer = 0
        for i in range(n + 1):
            for j in range(n + 1 - i):
                for a, b in product(range(3), repeat=2):
                    A, B = raised[j][a], raised[n - i - j][b]
                    answer += inv[i][a, b] * (
                        np.trace(A @ B) - np.trace(A) * np.trace(B)
                    )
        return answer / 4

    return term(0), term(1), 2 * term(2)


def area_correction(w, z, transverse):
    """The coefficient of ell^4 in area/(4 pi ell^2) at fixed volume."""
    f, u, v, c = w
    assert u == v
    # In the (+, -, z) basis the metric and Ricci tensor are diagonal.
    g = [2 * (f / (1 + sign * z) + u) for sign in (1, -1)] + [(f + c) / (1 - z**2)]
    a, b, d = [s.diff(z) / s for s in g]
    # Sectional curvatures of the three coordinate planes.
    xy = -a * b / (4 * g[2])
    xz = a * (a - d) / (4 * g[2])
    yz = b * (b - d) / (4 * g[2])
    r = 2 * (xy + xz + yz)
    assert r == scalar(w, z)
    norm = (xy + xz) ** 2 + (xy + yz) ** 2 + (xz + yz) ** 2
    dr = r.diff(z)
    lap = (
        transverse[1] / g[0]
        + transverse[-1] / g[1]
        + (dr.diff(z) - (a + b + d) * dr / 2) / g[2]
    )
    A = -r / 30
    B = (8 * r * r - 4 * norm - 18 * lap) / 12600
    return 5 * B / 3 - 11 * A * A / 9
