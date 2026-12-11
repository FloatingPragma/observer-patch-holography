"""Rational certificates for the least generalized eigenvalue of a finite contact meter."""

from fractions import Fraction
from math import ceil, floor
import numpy as np
from scipy.linalg import cholesky, eigh


def require(value, message):
    if not value:
        raise ValueError(message)


def certified_floor(h18, gram):
    """Certify E_lo <= min(z'H18 z/(18 z'G z)) <= E_hi using integer inequalities."""
    v, ray = eigh(h18, gram, subset_by_index=[0, 0])
    label = float(v[0] / 18)
    denominator = 10000
    low, high = floor(label * denominator) - 1, ceil(label * denominator) + 1
    # Positive definiteness at the lower endpoint. Integer Gram factors are
    # proposed in floating point. Only the final exact diagonal-dominance
    # and Rayleigh comparisons certify the endpoints.
    matrix = denominator * h18 - 18 * low * gram
    require(np.array_equal(matrix, matrix.T), "Asymmetric pencil")
    scaled = matrix.astype(float) / denominator
    slack = eigh(scaled, eigvals_only=True, subset_by_index=[0, 0])[0] / 2
    factor = cholesky(scaled - slack * np.eye(len(matrix)), lower=True)
    for scale in (2**16, 2**20, 2**24):
        z = np.rint(scale * factor).astype(np.int64)
        # Cauchy-Schwarz bounds every absolute intermediate dot product.
        maximum = max(sum(int(n) ** 2 for n in row) for row in z)
        require(maximum < 2**63, "Integer factor product could overflow")
        residual = scale**2 * matrix.astype(object) - denominator * (z @ z.T).astype(object)
        diag = np.diag(residual)
        margins = 2 * diag - np.abs(residual).sum(axis=1)
        if min(margins) > 0:
            break
    else:
        raise ArithmeticError("No certified lower endpoint")
    z = np.rint(1e8 * ray[:, 0]).astype(np.int64).astype(object)
    upper = z @ ((denominator * h18 - 18 * high * gram).astype(object) @ z)
    require(upper < 0, "No variational upper endpoint")
    return [low, high]


def exact_line_ray(operator, primitive, line, energy, cutoff):
    """Normalize an integer trial ray and bound its trace distance to the isolated input line."""
    basis = primitive[:90, :5].toarray()
    coefficients = np.linalg.lstsq(basis, line.reshape(-1, 90).T, rcond=None)[0].T
    integers = np.rint(1e9 * coefficients).astype(np.int64)
    z = np.asarray(primitive @ integers.ravel(), dtype=np.int64)
    norm = sum(int(v) ** 2 for v in z)
    label = round(1e6 * energy)
    # Cast to Python integers before scaling by the label.
    residual = 10**6 * np.asarray(operator @ z).astype(object) - 18 * label * z.astype(object)
    err2 = Fraction(sum(int(v) ** 2 for v in residual), (18 * 10**6) ** 2 * norm)
    gap = cutoff - Fraction(label, 10**6)
    require(gap > 0 and err2 < gap**2 * Fraction(1, 10**10), "Line error exceeds 1/100000")
    return z, norm


def effect_interval(numerator, denominator):
    f = Fraction(int(numerator), int(denominator))
    return [max(0, floor(10**6 * f) - 10), min(10**6, ceil(10**6 * f) + 10)]
