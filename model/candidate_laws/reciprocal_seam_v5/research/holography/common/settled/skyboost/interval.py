"""Rank and common-patch certificates from six unsigned frequencies per setting."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt

import numpy as np

MONOMIALS = tuple(combinations_with_replacement(range(4), 2))


def inverse(matrix):
    """Small exact Gauss-Jordan inverse."""
    n = len(matrix)
    rows = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        k = next(k for k in range(j, n) if rows[k][j])
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [a / rows[j][j] for a in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [
                    a - rows[i][j] * b for a, b in zip(rows[i], rows[j], strict=True)
                ]
    return np.array([row[n:] for row in rows], dtype=object)


def box(counts, n):
    # q=1/2, success of single-attempt X preparation=1/2.
    scale = (4, 2, 2)
    p = [[F(scale[i] * counts[2 * i + k][-1], n) for k in (0, 1)] for i in range(3)]
    m = sum(map(sum, p)) / 6
    dm = F(sum(scale), 3 * 2500)
    s = [(plus - minus) / 2 for plus, minus in p]
    assert m > dm
    v = [F(1), *(a / m for a in s)]
    errors = [
        F(0),
        *((F(scale[i], 2500) + abs(v[i + 1]) * dm) / (m - dm) for i in range(3)),
    ]
    return v, errors


def certificate(rows, n):
    # Use the *estimated* velocities to precondition. The targets are absent.
    design, errors, gamma = [], [], []
    for row in rows:
        v, e = box(row["admissions"], n)
        design.append([v[i] * v[j] for i, j in MONOMIALS])
        errors.append(
            [abs(v[i]) * e[j] + abs(v[j]) * e[i] + e[i] * e[j] for i, j in MONOMIALS]
        )
        r2 = sum((abs(v[i]) + e[i]) ** 2 for i in (1, 2, 3))
        assert r2 < 1
        z = F(10**12) / (1 - r2)
        gamma.append(isqrt(z.numerator // z.denominator) + 1)
    radius = max(map(sum, abs(inverse(design)) @ np.array(errors, dtype=object)))
    assert radius < 1
    return {
        "preconditioned_error_upper": (int(radius * 10**6) + 1) / 10**6,
        "gamma_upper": [x / 10**6 for x in gamma],
    }
