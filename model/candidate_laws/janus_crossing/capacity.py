"""Bounds for a uniformly hidden address on ideal independent Janus draws."""

from fractions import Fraction as F
from math import comb, isqrt
from functools import cache
from itertools import product

import numpy as np

from . import field

SCALE = 10**9
WEIGHTS = (12, 5, 2)


def upward(k, sign):
    """Bound S times binomial(3,k) (5^k + sign * sqrt(5^k)) / 432."""
    f = SCALE * comb(3, k)
    v = 5**k
    r = isqrt(f * f * v)
    return (f * v + (r + 1 if sign > 0 else -r) + 431) // 432


@cache
def error_curve(n):
    """Twice a symmetric pair error, rounded outwards in units 1/S."""
    width = max(WEIGHTS)
    steps = [(w * s, upward(k, s)) for k, w in enumerate(WEIGHTS, 1) for s in (-1, 1)]
    # An aligned triple distinguishes the two alternatives with certainty.
    assert sum(p for _, p in steps) < SCALE
    dist = np.array([SCALE], dtype=np.int64)
    results = [SCALE]
    for i in range(1, n + 1):
        next_row = np.zeros(len(dist) + 2 * width, dtype=np.int64)
        assert dist.max() <= SCALE
        for delta, p in steps:
            next_row[width + delta : width + delta + len(dist)] += p * dist
        dist = (next_row + SCALE - 1) // SCALE
        results.append(int(2 * dist[: width * i].sum() + dist[width * i]))
    return np.array(results, dtype=np.int64)


def accuracy_floor(masks):
    count = len(masks)
    codes = masks.reshape(count, -1).astype(np.int64)
    distance = (codes.shape[1] - codes @ codes.T) // 2
    hist = np.bincount(distance[np.triu_indices(count, 1)])
    errors = hist @ error_curve(len(hist) - 1)
    return 1 - F(int(errors), SCALE * count)


@cache
def moments():
    """E||g||^2 and E||g||^4 by integer Gram products on the 1,728 triples."""
    ids = field.table()[0]
    groups = [[] for _ in ids]
    for i, j, k in product(field.PORTS, repeat=3):
        value = tuple(field.COORDS[i] + field.COORDS[j] + field.COORDS[k])
        groups[ids[value]].append((int(field.SIDES[i, j]), int(field.CROSS[i, j]), k))
    second = fourth = odd2 = odd4 = F(0)
    for group in groups:
        n = len(group)
        parts = [0, 0]
        for (x, r, i), (y, s, j) in product(group, repeat=2):
            degree = r + s + int(field.CROSS[i, j])
            parts[degree % 2] += (
                x * y * int(field.SIDES[i, j]) * (5 if degree < 2 else 1)
            )
        # Squared norm a+b/sqrt(5).
        a, b = [F(v, 5 * n * n) for v in parts]
        second += n * a
        odd2 += n * b
        fourth += n * (a * a + b * b / 5)
        odd4 += 2 * n * a * b
    assert odd2 == odd4 == 0
    return second / 1728, fourth / 1728


def information(masks):
    """Upper bound in nats. The launch is uniform within its bank."""
    n, h, t = masks.shape
    alpha, beta = moments()
    c = (F(1, 3) - alpha) / 3
    r = alpha
    upper = F(0)
    for j in range(t):
        biases = masks[:, :, j].astype(np.int64).sum(axis=0)
        upper += h * (alpha / 6 + beta / 15) * r - alpha * alpha * F(
            int(biases @ biases), 6 * n * n
        )
        r = alpha + c * r
    return upper


@cache
def comparison_ceiling():
    """Information of the symmetric binary input, with an outward series tail."""
    total = F(694, 1000)
    for k in (1, 2, 3):
        q = F(1, 5**k)
        value = sum(q**i / (2 * i * (2 * i - 1)) for i in range(1, 5))
        value += q**5 / (90 * (1 - q))
        total += comb(3, k) * 5**k * value
    return total / 216


def ordered_information(masks):
    """Known bank, equiprobable candidate subset, selected receivers and windows."""
    n = masks.shape[0]
    biases = masks.astype(np.int64).sum(axis=0).ravel()
    return len(biases) * comparison_ceiling() - F(int(biases @ biases), 54 * n * n)
