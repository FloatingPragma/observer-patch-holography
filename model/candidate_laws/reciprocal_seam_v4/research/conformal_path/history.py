"""Inference from registered one-pair measurements on matched preparations."""

import numpy as np

H = 1 / 3
KAPPA = 18
LINK = 3
SCALE = (KAPPA / (LINK * H)) ** 2


def ordered(probabilities):
    """Return C(0),...,C(N-1) from P_X, P_Y at stops 0,...,N."""
    p = np.asarray(probabilities)
    if (
        p.ndim != 2
        or p.shape[1] != 2
        or len(p) < 2
        or not np.all((0 <= p) & (p <= 1))
        or not np.array_equal(p[0], [1, 0.5])
    ):
        raise ValueError(
            "Expected two probabilities at each stop including preparation"
        )
    k = 2 * p[:, 0] - 1 - 1j * (2 * p[:, 1] - 1)
    if np.any(abs(k) == 0):
        raise ValueError("A zero visibility cannot determine a logarithm")
    previous = np.r_[k[1].conjugate(), k[:-2]]
    return -SCALE * np.log(k[1:] * previous / k[:-1] ** 2)


def pullback(angles, source, target, length):
    """Real time weights for target E(0) in terms of source E(0),...,E(length-1)."""
    angles, source, target = map(np.asarray, (angles, source, target))
    if len(angles) * 2 > length or np.any(source == 0):
        raise ValueError("Need visible modes and a complete horizon")
    v = np.exp(-1j * np.outer(angles, np.arange(length)))
    rows = np.vstack((v.real, v.imag))
    rhs = np.r_[target / source, np.zeros(len(angles))]
    weights, _, rank, sv = np.linalg.lstsq(rows, rhs, rcond=None)
    if rank != len(rows):
        raise ArithmeticError("Numerically unresolved time basis")
    return weights, sv[0] / sv[-1]


def transfer(correlation, weights, last):
    """Time differences in the translated product use Hermitian symmetry."""
    if len(correlation) < len(weights) + last:
        raise ValueError("Missing time differences")
    autoc = np.correlate(weights, weights, mode="full")
    diffs = np.arange(1 - len(weights), len(weights))
    indices = np.arange(last + 1)[:, None] + diffs
    z = correlation[abs(indices)]
    return np.where(indices >= 0, z, z.conj()) @ autoc


def pair_readings(correlation):
    """Reintegrate the second difference for a strict pair against zero background."""
    c = np.asarray(correlation)
    first = -c[0].real / (2 * SCALE) - 1j * H * LINK**2 / (2 * KAPPA)
    k = np.exp(np.cumsum(first - np.r_[0, np.cumsum(c[1:])] / SCALE))
    return np.column_stack(((1 + k.real) / 2, (1 - k.imag) / 2))


def error_bound(prob_error, min_visibility, l1, stop):
    """Worst absolute error in each target probability for exact filter coefficients.

    min_visibility is a lower bound on the true visibilities. Treat the
    time, gains and geometry as exact in this comparison.
    """
    if not (0 < min_visibility <= 1 and 0 <= prob_error and l1 >= 0 and stop >= 1):
        raise ValueError("Check error bounds")
    relative = 2 * np.sqrt(2) * prob_error / min_visibility
    if relative >= 1:
        raise ValueError("Visibility is unresolved")
    err = -4 * np.log1p(-relative)
    if err + np.sqrt(3) / KAPPA >= np.pi:
        raise ValueError("The phase branch is unresolved")
    return np.expm1(err * l1**2 * stop**2 / 2) / 2
