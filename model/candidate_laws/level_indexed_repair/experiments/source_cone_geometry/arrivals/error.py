"""An integer certificate for the stability of the first-arrival exclusion."""

from functools import cache
from itertools import product


def positive(matrix):
    """Certify positive definiteness by rounding each Schur complement down.

    Use the lower triangle. A correction m I dominates any symmetric
    m x m matrix whose entries have absolute value below one.
    """
    for k, row in enumerate(matrix):
        pivot = row[k]
        if pivot <= 0:
            return False
        m = len(matrix) - k - 1
        for i in range(k + 1, len(matrix)):
            b = matrix[i]
            factor = b[k]
            for j in range(k + 1, i + 1):
                b[j] -= (factor * matrix[j][k]) // pivot
            b[i] -= m
    return True


def certify(rows, bound):
    """Check sum ||partial_j P||^2 < bound^2 ||P||^2 on the supplied rows."""
    # Use Python integers throughout, including moments of degree twelve.
    assert type(bound) is int and bound > 0
    assert rows and all(len(z) == 4 and all(type(t) is int for t in z) for z in rows)
    powers = [[tuple(x**k for k in range(13)) for x in axis] for axis in zip(*rows)]
    samples = list(zip(*powers))

    @cache
    def moment(a, b, c, d):
        return sum(x[a] * y[b] * z[c] * w[d] for x, y, z, w in samples)

    def form(u, v):
        exponents = [s + t for s, t in zip(u, v)]
        value = bound**2 * moment(*exponents)
        for k in range(4):
            if u[k] and v[k]:
                exponents[k] -= 2
                value -= u[k] * v[k] * moment(*exponents)
                exponents[k] += 2
        return value

    terms = [t for t in product(range(7), repeat=4) if sum(t) <= 6]
    assert len(terms) == 210
    matrix = [[form(u, v) << 80 for v in terms[:i + 1]] for i, u in enumerate(terms)]
    return positive(matrix)
