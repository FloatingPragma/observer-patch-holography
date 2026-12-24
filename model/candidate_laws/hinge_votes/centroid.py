"""Bounds on the time centroid of a finite measured response."""

from itertools import combinations
from flint import fmpq as Q


def weights(group, errors, high):
    # Three times the squared length of each orthogonal component.
    lo = hi = Q(0)
    for words, e in zip(group.T, errors, strict=True):
        if high:
            terms = [(x - y, 2 * e) for x, y in combinations(words, 2)]
        else:
            terms = [(sum(words), 3 * e)]
        for value, width in terms:
            lo += max(0, abs(value) - width) ** 2
            hi += (abs(value) + width) ** 2
    return lo, hi


def centroid(signal, errors, high):
    sums = [weights(x, errors, high) for x in signal]
    lo, hi = zip(*sums, strict=True)
    if not sum(lo):
        raise ValueError("Unresolved response")

    def moment(row):
        return sum(i * w for i, w in enumerate(row))

    return moment(lo) / sum(hi), moment(hi) / sum(lo)


def outward(interval):
    a, b = interval
    return [int((1000000 * a).floor()), -int((-1000000 * b).floor())]


def minus(x, y):
    return [x[0] - y[1], x[1] - y[0]]


def pair(signal, errors):
    return [outward(centroid(signal, errors, high)) for high in (False, True)]


def cross(near, far):
    """Residual if both centroids shift by one common amount."""
    return minus(minus(far[1], far[0]), minus(near[1], near[0]))
