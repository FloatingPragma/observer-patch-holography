"""A local phase reader allowing one unknown disturbed lane and a free gain."""

from itertools import combinations
from flint import fmpq as Q
import numpy as np
from .phase import templates


def calibrate(panel, error, length):
    # The steady launch has just two possible values on each lane.
    clean = []
    for row, alphabet in zip(panel, ((Q(-2), Q(2)), (Q(6, 5), Q(14, 5))), strict=True):
        words = []
        for x in row:
            good = [y for y in alphabet if abs(x - y) <= error]
            if len(good) != 1:
                raise ValueError("Unresolved calibration")
            words.append(good[0])
        clean.append(np.array(words, dtype=object))
    return templates(*clean, length)


def fits(actual, predicted, error):
    low = Q(0)
    high = None
    for a, b in zip(actual, predicted, strict=True):
        if b:
            x, y = sorted(((a - error) / b, (a + error) / b))
            low = max(low, x)
            high = y if high is None else min(high, y)
        elif abs(a) > error:
            return False
    return high is None or high > 0 and high >= low


def decode(waves, reading, error):
    return [
        [t, 3 - i - j]
        for t, p in enumerate(waves[2:], 3)
        for i, j in combinations(range(3), 2)
        if fits([reading[i], reading[j]], [p[i], p[j]], error)
    ]


def separation(reading, error):
    return min(abs(a - b) - 2 * error for a, b in combinations(reading, 2))
