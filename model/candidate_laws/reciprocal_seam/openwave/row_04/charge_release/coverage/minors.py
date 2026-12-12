"""Exact detector inequality and number-sector bound for the 52–56 comparison."""

from fractions import Fraction as Q
from itertools import product

import sympy as sp

GAMMA = Q(928, 10000)
BETA = Q(604, 10000)
A = (Q(8568, 100000), Q(8569, 100000))
B = (Q(6430, 100000), Q(6431, 100000))
GRID = 10**15
UNIT = 10**11


def matrix_check(D):
    """Leading principal minors. Only the compact output is rounded down."""
    if len(D) != 2 or any(len(row) != 26 for row in D):
        raise ValueError("expected a 2 by 26 detector")

    def entry(z):
        x, y = z
        if type(x) is not int or type(y) is not int:
            raise ValueError("expected integer quadratures")
        return (sp.Integer(x) + sp.I * y) / UNIT

    raw = sp.Matrix([[entry(z) for z in row] for row in D])
    M = sp.zeros(4)
    for i in range(raw.cols):
        d = raw[:, i]
        R = (d * d.adjoint()).expand()
        inverse = sp.eye(2) - R / (1 + sp.trace(R))
        M += sp.kronecker_product(inverse, R.conjugate()).expand()
    h = sp.Matrix([1, 0, 0, 1])
    g = sp.Rational(GAMMA.numerator, GAMMA.denominator)
    slack = sp.eye(4) - g * h * h.T / (1 + 2 * g) - M
    if slack != slack.adjoint():
        raise ValueError("non-Hermitian slack")
    minors = [slack[:i, :i].det(method="domain-ge") for i in range(1, 5)]
    if not all(z.is_Rational and z > 0 for z in minors):
        raise ValueError("failed principal minor")
    return [int((GRID * z) // 1) for z in minors]


def coefficients(a, b):
    """Constant and linear brackets of the determinant in MINORS.md."""
    g, t = GAMMA, BETA
    return (
        t**2 + t * g * (a + b) + (2 * g - 1) * a * b,
        t * (1 + g) + 2 * g * a + (2 * g - 1) * b,
        t * (1 + g) + 2 * g * b + (2 * g - 1) * a,
    )


def certify(D):
    """The caller separately encloses the Gram eigenvalues in A and B."""
    minors = matrix_check(D)
    # Each expression is affine in each argument separately.
    corners = [coefficients(a, b) for a, b in product(A, B)]
    lower = [min(terms) for terms in zip(*corners, strict=True)]
    if min(*lower, GAMMA, BETA, *A, *B) <= 0 or GAMMA >= 1 or min(minors) <= 0:
        raise ValueError("insufficient margins")
    return dict(
        gamma=str(GAMMA),
        beta=str(BETA),
        a_bounds=list(map(str, A)),
        b_bounds=list(map(str, B)),
        minor_scale=GRID,
        minors_floor=minors,
        coefficients_min=list(map(str, lower)),
    )


if __name__ == "__main__":
    import json
    from pathlib import Path

    data = json.loads(
        (Path(__file__).resolve().parents[1] / "electric.json").read_bytes()
    )
    if data["unit"] != UNIT:
        raise ValueError("detector scale")
    print(json.dumps(certify(data["prediction"]), indent=2))
