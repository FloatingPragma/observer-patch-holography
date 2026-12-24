"""Test minimum delay on each route, allowing the other phases to vary by setting."""

from math import log
import numpy as np

from .. import clock
from . import pairs

N = 24
LOWER = (0, 2, 4, 6, 12, 18)
BUDGET = log(1000)


def vertices():
    points = []
    cuts = []
    for on_link in range(N + 1):
        if on_link in LOWER:
            cuts.append(len(points))
        for opening in range(N - on_link + 1):
            for sending in range(on_link + 1):
                points.append(
                    [opening, sending, on_link - sending, N - on_link - opening]
                )
    theta = np.asarray(points) * clock.LOW / N
    theta = np.column_stack((theta, np.full(len(points), clock.RHO * clock.LOW)))
    return theta, cuts


def envelopes(terms, eps):
    theta, cuts = vertices()
    z = np.ascontiguousarray(np.exp(-1j * pairs.CHARS.ix @ theta.T))
    pad = eps + 2 * (clock.LOW / N) ** 2
    low = np.empty((len(terms), len(cuts)))
    high = np.empty_like(low)
    for start in range(0, len(terms), 512):
        sl = slice(start, start + 512)
        prob = abs(terms[sl] @ z) ** 2
        a = np.minimum.reduceat(prob, cuts, axis=1)
        b = np.maximum.reduceat(prob, cuts, axis=1)
        low[sl] = np.minimum.accumulate(a[:, ::-1], axis=1)[:, ::-1] - pad
        high[sl] = np.maximum.accumulate(b[:, ::-1], axis=1)[:, ::-1] + pad
    return low.clip(0, 1), high.clip(0, 1)


def required(excess, charges):
    """Minimum total exception weight, spent first on the most valuable rows."""
    if excess <= 0:
        return 0.0
    cost = np.sort(charges)[::-1]
    paid = np.cumsum(cost)
    j = np.searchsorted(paid, excess)
    if j == len(cost):
        raise ArithmeticError("even unrestricted timing excluded")
    previous = paid[j - 1] if j else 0.0
    return float(j + (excess - previous) / cost[j])


def assess(y, p, lo, hi, all_lo, all_hi):
    q = np.clip(p, lo, hi)
    if not ((q > 0) & (q < 1) & (all_lo <= lo) & (lo <= hi) & (hi <= all_hi)).all():
        raise ValueError("invalid probability interval")
    log_gain = np.where(y, np.log(p) - np.log(q), np.log1p(-p) - np.log1p(-q))
    slope = (p - q) / (q * (1 - q))
    best = np.where(slope > 0, all_hi, all_lo)
    cost = np.maximum(0, (best - q) * slope)
    total = float(log_gain.sum())
    lower = required(total - BUDGET, cost)
    return dict(
        informative=int((q != p).sum()),
        log_gain=total,
        exceptions=lower,
        fraction=lower / len(p),
    )


def score(data, eps, observed):
    terms = data["terms"].copy()
    terms[:, -1] *= np.where(data["end"] % 2, 1j, -1j)
    p = (abs(terms @ pairs.ORDINARY) ** 2).clip(1.0e-12, 1 - 1.0e-12)
    lo, hi = envelopes(terms, eps)
    return {
        f"{k}/{N}": assess(observed, p, lo[:, j], hi[:, j], lo[:, 0], hi[:, 0])
        for j, k in enumerate(LOWER)
        if j
    }
