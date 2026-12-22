"""Exact probabilities for the source census on an unreweighted clock itinerary."""

from collections import Counter
from fractions import Fraction as Q
from math import comb
from itertools import product


def traveller_probabilities(schedule, width, steps=12, attempts=12):
    """A first-return recursion on the signed native closing walk, in rational arithmetic."""
    rates = []
    for q in schedule:
        if q <= 0:
            raise ValueError("The service intervals must be positive")
        rates.extend([Q(1, 2)] * (q - 1))
        if q == 1:
            rates.append(Q(0))
            continue
        if q >= 2**width:
            rates.append(Q(1, 2))
            continue
        choices = 1 << (q - 1).bit_length()
        extend = (1 - (1 - Q(q, choices)) ** attempts) / q
        live = {-1: Q(1, 2), 1: Q(1, 2)}
        returned = Q(0)
        for _ in range(1, steps):
            following = Counter()
            for x, weight in live.items():
                for y in (x - 1, x + 1):
                    branch = weight * extend / 2
                    if y:
                        following[y] += branch
                    else:
                        returned += branch
            live = following
        rates.append((1 - returned) / 2)
    return rates


def joint_counts(probabilities):
    """Predict the two counts without using a recorded traveller or home post."""
    ordinary = [Q(1)]
    for p in probabilities:
        if not 0 <= p <= 1:
            raise ValueError("Invalid traveller probability")
        following = [Q(0)] * (len(ordinary) + 1)
        for n, chance in enumerate(ordinary):
            following[n] += chance * (1 - p)
            following[n + 1] += chance * p
        ordinary = following
    joint = {
        (n, c): chance * Q(comb(n, c), 2**n)
        for n, chance in enumerate(ordinary)
        if chance
        for c in range(n + 1)
    }
    if sum(joint.values()) != 1:
        raise ArithmeticError("The source forecast lost probability")
    return joint


def total_counts(joint):
    answer = Counter()
    for (ordinary, coincidence), chance in joint.items():
        answer[ordinary + coincidence] += chance
    return dict(sorted(answer.items()))


def quantile(weights, level):
    cumulative = Q(0)
    for value, chance in sorted(weights.items()):
        cumulative += chance
        if cumulative >= level:
            return value
    raise ValueError("Unattainable quantile")


def aperture_check():
    """Compare the finite covariance identity with every home history on four posts."""
    left = (Q(2), Q(1, 3), Q(0), Q(1))
    right = (Q(0), Q(3, 4), Q(5), Q(1, 2))
    events = []
    for bits in product((0, 1), repeat=len(left)):
        events.append(
            tuple(
                sum(w * b for w, b in zip(weights, bits, strict=True))
                for weights in (left, right)
            )
        )
    count = len(events)
    first = [sum(event[i] for event in events) / count for i in (0, 1)]
    covariance = sum((a - first[0]) * (b - first[1]) for a, b in events) / count
    expected = sum(a * b for a, b in zip(left, right, strict=True)) / 4
    if first != [sum(left) / 2, sum(right) / 2] or covariance != expected:
        raise ArithmeticError(
            "The complete aperture census violates the finite identity"
        )
    return {
        "configurations": count,
        "means": list(map(str, first)),
        "covariance": str(covariance),
    }
