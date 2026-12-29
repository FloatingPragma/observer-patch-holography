"""What two observers can infer from local angles. No product, setting or clock input."""

from fractions import Fraction
from functools import cache
from math import comb, fsum, log, sqrt

from ...janus import network

SCALE = 18/5
CODES = range(11)
COS = (1, (sqrt(5)-1)/4, -(sqrt(5)+1)/4)
THRESHOLD = 12000


def contrast(axis, p, reply):
    """0 means axial. Otherwise keep the relative slot and orientation only."""
    a, b = network.side(axis, p), network.side(axis, reply)
    ring = network.frames.R[axis]
    i, j = network.pole(p, a), network.pole(reply, b)
    if i == axis or j == axis:
        return 0
    return 1 + (ring.index(j)-ring.index(i)) % 5 + 5*(a != b)


def distribution(n):
    """Turns on a paired contact, modulo five, under ideal independent requests."""
    weights = [0]*5
    for j in range(n+1):
        weights[j % 5] += comb(n, j)*5**j
    return tuple(Fraction(w, 6**n) for w in weights)


def likelihood(code, step):
    if not code:
        return 11/36
    gap = (code-1-step) % 5
    sign = 1 if code <= 5 else -1
    return (5+sign*(1+4*COS[min(gap, 5-gap)]))/72


@cache
def table(n, shared):
    weights = [float(t) for t in distribution(n)]
    conditional = [[likelihood(c, j) for j in range(5)] for c in CODES]
    marginal = [sum(w*q for w, q in zip(weights, row, strict=True)) for row in conditional]
    if not shared:
        return [a*b for a in marginal for b in marginal]
    return [sum(w*p*q for w, p, q in zip(weights, a, b, strict=True))
            for a in conditional for b in conditional]


def score(histogram, probabilities):
    if any(not probabilities[i] for i in histogram):
        return -float("inf")
    return fsum(count*log(probabilities[i]) for i, count in histogram.items())


def select(scores):
    """An unresolved entry is -1. Label the strength by integer log units."""
    top, runner = sorted(range(len(scores)), key=scores.__getitem__, reverse=True)[:2]
    if scores[top] == -float("inf"):
        raise ValueError("No compatible law")
    if scores[runner] == -float("inf"):
        return [top, "support"]
    margin = scores[top]-scores[runner]
    return [top if margin >= log(THRESHOLD) else -1, int(margin)]
