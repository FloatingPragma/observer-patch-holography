"""Optical accounts of the full order with free or equal intervals."""
from fractions import Fraction as F
from heapq import heappop, heappush

import numpy as np


def marks(length, base):
    """Auxiliary labels only. No repair step is used as elapsed time."""
    if type(base) is not int or base < 6 or length < 1:
        raise ValueError("Require integer base >= 6 and a positive horizon")
    return [-base-5, -base-3, -base-1] + [
        k*(base+F(1, 4*length)) for k in range(length+1)]


def cross(t, slot, base):
    """Unit segment. Speed changes at zero, including on an occupied segment."""
    if t >= 0:
        return t+base
    cost = base+2*(3-slot)
    if t+cost <= 0:
        return t+cost
    return (t+cost)*F(base, cost)


def even_cross(t, slot, speed=F(1, 3)):
    """Unit segment with three stages keyed to the author's hand."""
    if t >= 0:
        return t+1
    # No launch precedes -3. No first hop completes before -1.
    left = 1-max(0, -1-t)*speed
    start = max(-1, t)
    middle = max(speed, 1-(3-slot)*speed)
    if left <= -start*middle:
        return start+left/middle
    return left+start*middle


def earliest(chart, source, t, travel):
    times = {source: t}
    heap = [(t, source)]
    while heap:
        current, i = heappop(heap)
        if current != times[i]:
            continue
        for slot, j in enumerate(chart[i], 1):
            arrival = travel(current, slot)
            if j not in times or arrival < times[j]:
                times[j] = arrival
                heappush(heap, (arrival, j))
    return times


def predict(chart, length, base):
    """One change with unequal intervals."""
    return schedule(chart, marks(length, base), lambda t, s: cross(t, s, base))


def even(chart, length, speed=F(1, 3)):
    """Two changes with equal intervals."""
    if not F(1, 3) <= speed < F(1, 2):
        raise ValueError("The speed must be in [1/3, 1/2)")
    return schedule(chart, list(range(-3, length+1)), lambda t, s: even_cross(t, s, speed))


def schedule(chart, times, travel):
    """First reachable version at each home, or the number of versions if none."""
    n, size = len(chart), len(times)
    cut = np.full((n, size, n), size, dtype=int)
    for h in range(n):
        for k, t in enumerate(times):
            arrivals = earliest(chart, h, t, travel)
            for j in range(n):
                cut[h, k, j] = next((v for v, s in enumerate(times) if arrivals[j] <= s),
                                    size)
    return cut
