"""Anonymous reader. No service, preparation parameters, address or seed inputs."""

from itertools import combinations
from math import prod, sqrt

PAIRS = tuple(combinations(range(4), 2))


def contrasts(signs, axis):
    if len(signs) != 19 or not set(signs) <= {-1, 1}:
        raise ValueError("Expected the nineteen received signs")
    a, b = signs[:8:2], signs[1:8:2]
    s, h = signs[8:18:2], signs[9:18:2]
    q = [prod(s[: i + 1]) for i in range(4)]
    y = [-q[i] * a[i] for i in range(4)]
    z = [-y[i] * b[i] for i in range(4)]
    r = signs[-1]
    x = prod(h) * prod(b) * r
    if axis == "X":
        return (x,)
    if axis == "Y":
        return tuple(v * prod(s) * x for v in y)
    if axis == "Z":
        return tuple(v * prod(s) * r for v in z)
    if axis == "pairs":
        return tuple(-y[i] * y[j] * x for i, j in PAIRS) + tuple(
            z[i] * z[j] for i, j in PAIRS
        )
    raise ValueError(axis)


def window(value, n):
    # Outward decimal ceilings of sqrt(2 log(13200) / n).
    w = {3072: 0.079, 1536: 0.112, 512: 0.193}[n]
    return max(-1, value - w), min(1, value + w)


def absolute(box):
    a, b = box
    return (0 if a <= 0 <= b else min(abs(a), abs(b))), max(abs(a), abs(b))


def times(*boxes):
    lo = hi = 1
    for a, b in boxes:
        values = a * lo, a * hi, b * lo, b * hi
        lo, hi = min(values), max(values)
    return lo, hi


def norm(t, w):
    return sqrt(max(0, 1 - w * w) / (1 + t * t))


def recover(h, r, w):
    """Cover every allowed direction with positive first component."""
    if h[0] <= 0:
        raise ValueError("Zero response still possible")
    inv = (1 / h[1], 1 / h[0])
    t = times(r, inv)
    a, b = absolute(t)
    c, d = absolute(w)
    first = norm(b, d), norm(a, c)
    return first, times(first, t), w


def infer(totals):
    # Input comprises just the nine signed sums. Fixed cohort lengths.
    (total,), ys, zs = totals
    h = window(total / 3072, 3072)
    if h[0] <= 0:
        raise ValueError("Cannot invert at this resolution")
    r = [window(v / 3072, 3072) for v in ys]
    w = [window(v / 3072, 3072) for v in zs]
    directions = [recover(h, a, b) for a, b in zip(r, w, strict=True)]
    pairs = [times(r[i], r[j], (1 / h[1], 1 / h[0])) for i, j in PAIRS]
    pairs.extend(times(w[i], w[j]) for i, j in PAIRS)
    return directions, pairs
