"""Finite identifiability from population probabilities, outside the sample fit."""

from math import comb, sqrt

import numpy as np


def levels(histogram):
    """Normalized factorial moments for K with one fixed number of questions."""
    n = len(histogram) - 1
    if n < 3:
        raise ValueError("At least three questions required")
    moments = np.array(
        [
            sum(comb(i, r) * v for i, v in enumerate(histogram)) / comb(n, r)
            for r in range(4)
        ]
    )
    _, m1, m2, m3 = moments
    var = m2 - m1**2
    if abs(moments[0] - 1) > 1e-10 or var <= 1e-12:
        raise ValueError("No resolved two-rate mixture")
    total = (m3 - m2 * m1) / var
    diff = total**2 - 4 * (total * m1 - m2)
    if diff <= 0:
        raise ValueError("No distinct rates")
    return (total - sqrt(diff)) / 2, (total + sqrt(diff)) / 2


def cosine(sequence, p, q):
    """Eliminate both diagonal contributions, leaving the two quadratures."""
    seq = np.asarray(sequence)
    if len(seq) < 6:
        raise ValueError("Six probabilities required")
    r = seq[2:] - (p + q) * seq[1:-1] + p * q * seq[:-2]
    x = 2 * sqrt(p * q) * r[1:-1]
    y = r[2:] + p * q * r[:-2]
    if np.max(abs(x)) < 1e-12 * np.max(abs(seq)) or not np.any(x):
        raise ValueError("No visible phase component")
    return float((x @ y) / (x @ x))


def recover(probabilities):
    """Use only the two columns Pr(K=k|n), Pr(K=k,G|n) on a short triangle."""
    p, q = levels([probabilities(20, k)[0] for k in range(21)])

    # Six consecutive expectations per axis. The other count stays fixed.
    def row(k, w):
        return probabilities(k + w, k)[1] / comb(k + w, k)

    ready = cosine([row(20 + i, 0) for i in range(6)], p, q)
    wait = cosine([row(20, i) for i in range(6)], 1 - p, 1 - q)
    return (p, q), ready, wait
