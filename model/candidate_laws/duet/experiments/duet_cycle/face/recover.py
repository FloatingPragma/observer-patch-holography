"""A triangular reconstruction using only four return counts at each of five homes."""

from itertools import product
from math import sqrt

import numpy as np
from scipy.stats import beta

from ..echoes import distances, layout
from .execute import SIZES

TAIL = 0.01 / (2 * 255)
P = np.exp((sqrt(5) - 3) / 32)
SQ = P**2 * np.exp(-np.arange(3) / 32)
SIGNS = np.array([1, -1, -1, 1])


def layers():
    d = np.array([[distances(i)[j] for j in range(20)] for i in range(5)])
    return tuple(np.where(d.min(axis=0) == r)[0] for r in range(4))


def contact():
    a = -np.eye(20)
    for i, adj in enumerate(layout()[0]):
        a[i, adj] = 1 / 3
    return a


def matrix(x):
    p = np.sqrt(x)
    return np.eye(20) + p[:, None] * contact() * p


def amplitude(x, n):
    d = matrix(x)
    old, current = np.eye(20), d
    for _ in range(1, n):
        old, current = current, 2 * d @ current - old
    return np.diag(current)[:5]


def block(x, r, sites):
    profile = x.copy()
    profile[sites] = 0.0
    known = amplitude(profile, 2 * r)
    profile[sites] = 1.0
    shortest = np.linalg.matrix_power(matrix(profile), r)[:5, sites]
    return known, 2 ** (2 * r - 1) * shortest**2


def continuous(probabilities):
    """Inverse on ideal probabilities in the proved sign domain."""
    probs = np.asarray(probabilities, dtype=float)
    if probs.shape != (5, 4) or not np.all((0 <= probs) & (probs <= 1)):
        raise ValueError("Expected twenty probabilities")
    a = np.sqrt(probs) * SIGNS
    x = np.zeros(20)
    x[:5] = 1 - a[:, 0]
    for r, sites in enumerate(layers()[1:], 1):
        earlier = np.concatenate(layers()[:r])
        if not np.all((x[earlier] >= 0.894 - 1e-11) & (x[earlier] <= 0.954 + 1e-11)):
            raise ValueError("Outside the certified box")
        offset, weight = block(x, r, sites)
        x[sites] = np.linalg.solve(weight, a[:, r] - offset)
    # Allow for solving the three systems at a closed endpoint.
    if not np.all((x >= 0.894 - 1e-11) & (x <= 0.954 + 1e-11)):
        raise ValueError("Outside the certified box")
    return np.clip(x, 0.894, 0.954)


def limits(k, n):
    if np.any((k < 0) | (k > n)):
        raise ValueError("Impossible return count")
    return (
        np.where(k == 0, 0, beta.ppf(TAIL, k, n - k + 1)),
        np.where(k == n, 1, beta.isf(TAIL, k + 1, n - k)),
    )


def recover(hits):
    counts = np.asarray(hits)
    if counts.shape != (5, 4):
        raise ValueError("Five listeners and four stops required")
    lo, hi = limits(counts, np.array(list(SIZES.values())))
    choices = np.array(list(product(range(3), repeat=5)))
    solutions = [np.full(20, -1)]
    for r, sites in enumerate(layers()):
        out = []
        for candidate in solutions:
            if r == 0:
                prop = (1 - SQ[choices]) ** 2
            else:
                offset, weight = block(
                    np.where(candidate < 0, 0, SQ[candidate]), r, sites
                )
                prop = (offset + SQ[choices] @ weight.T) ** 2
            keep = np.all((lo[:, r] <= prop) & (prop <= hi[:, r]), axis=1)
            for prices in choices[keep]:
                nxt = candidate.copy()
                nxt[sites] = prices
                out.append(nxt)
        solutions = out
    return solutions
