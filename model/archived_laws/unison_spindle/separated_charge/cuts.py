"""Test outward sums away from isolated changes in delivered load words."""

from math import sqrt
from statistics import NormalDist

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path

BANDS = (0, 1, 2, 4, 8)
# Two readings in five bands on three panels.
CRITICAL = NormalDist().inv_cdf(1 - 0.01 / (2 * 2 * len(BANDS) * 3))


def layout(incidence):
    """For each origin return its closed neighborhoods and weighted cuts."""
    d = sparse.csr_matrix(incidence, dtype=float)
    a = abs(d)
    if np.any(d.sum(axis=0)) or np.any(a.sum(axis=0) != 2) or np.any(a.data != 1):
        raise ValueError("Invalid oriented contacts")
    adjacency = a @ a.T
    adjacency.setdiag(0)
    adjacency.eliminate_zeros()
    distance = shortest_path(adjacency, directed=False, unweighted=True)
    if not np.isfinite(distance).all():
        raise ValueError("Disconnected comparison graph")
    distance = distance.astype(int)
    for width in BANDS:
        last = max(0, 2 * width - 1)
        operator = sparse.csr_matrix(d.shape)
        cost = np.zeros(len(distance))
        for radius in range(width, last + 1):
            ball = sparse.csr_matrix(distance <= radius, dtype=float)
            cut = ball @ d
            size = np.asarray(abs(cut).sum(axis=1)).ravel()
            factor = np.divide(1, size, out=np.zeros_like(size), where=size > 0)
            operator += sparse.diags(factor) @ cut
            cost += factor
        yield width, (ball, operator, cost)


def weights(loads, band):
    """Choose centers using only inventory differences. Keep reused readings."""
    neighbors, operator, cost = band
    loads = np.asarray(loads, dtype=int)
    if np.any(loads.sum(axis=1) != loads[0].sum()):
        raise ValueError("Unbalanced inventory")
    net = np.zeros_like(loads)
    strength = np.zeros(loads.shape[1], dtype=int)
    count = 0
    lag = 1
    while lag < len(loads):
        difference = loads[lag:] - loads[:-lag]
        occupied = (neighbors @ (difference.T != 0)).T
        gains = np.where(occupied == 1, difference, 0)
        count += int(np.count_nonzero(gains))
        strength += (gains**2).sum(axis=0)
        net[lag:] += gains
        net[:-lag] -= gains
        lag *= 2
    return count, float(strength @ cost), (operator.T @ net.T).T


def compare(loads, closing, opening, bands):
    """The two independent electric readings refer to the same endpoints."""
    if closing.shape != opening.shape or len(closing) != len(loads):
        raise ValueError("Mismatched intervals")
    result = {}
    for width, band in bands.items():
        n, target, w = weights(loads, band)
        a = float(np.sum(w * closing))
        b = float(np.sum(w * opening))
        result[width] = (
            n,
            target,
            1.5 * float(np.sum(w * w)),
            (a + b) / 2,
            (a - b) / 2,
        )
    return result


def summarize(rows):
    results = {}
    for width in BANDS:
        n, target, noise, signal, control = map(
            sum, zip(*(r[width] for r in rows), strict=True)
        )
        if not n:
            results[width] = dict(centers=0)
            continue
        if not (noise > 0 and target > 0):
            raise ValueError("Empty cut in an occupied band")
        error = CRITICAL * sqrt(noise) / target
        low = max(0, abs(signal) / target - error)
        results[width] = dict(
            centers=n,
            signal=signal / target,
            control=control / target,
            radius=error,
            predicted=target / (12 * n),
            lower=low**2 * target / (12 * n),
        )
    return results
