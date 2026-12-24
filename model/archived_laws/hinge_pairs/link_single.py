"""One opening, two arrivals and no corner matching. Read a common gain from unequal inputs."""

from fractions import Fraction as Q
import numpy as np


def scale(x, y):
    i = next((k for k in (1, 2) if x[k] != x[0]), None)
    if i is None:
        if np.any(y != y[0]):
            raise ValueError("Equal inputs have unequal returns")
        return None
    gain, r = divmod(y[0] - y[i], x[i] - x[0])
    if r or gain <= 0 or np.any(y + gain * x != y[0] + gain * x[0]):
        raise ValueError("Inconsistent return slope")
    return int(gain)


def read(two, across, back):
    if two.shape != (2, len(across), 3, 3):
        raise ValueError("Require two arrivals")
    x, z = two.sum(axis=2)
    if not x.all() or np.any(np.sign(x) != -np.sign(x[across, back])):
        raise ValueError("Bad reciprocal signs")
    y = np.sign(x[across, back]) * z[across, back]
    local = [scale(a, b) for a, b in zip(x, y, strict=True)]
    estimates = set(local) - {None}
    if len(estimates) != 1:
        raise ValueError("No unique common gain")
    gain = estimates.pop()
    rates = []
    for a, b in zip(x, y, strict=True):
        total = sum(a)
        if not total:
            raise ValueError("No response stimulus")
        row = {
            Q(int(v + gain * u), int(2 * gain * total))
            for u, v in zip(a, b, strict=True)
        }
        if len(row) != 1 or min(row) <= 0:
            raise ValueError("No consistent rate")
        rates.append(row.pop())
    return gain, np.array(rates, dtype=object), local


def audit_rings(s, first, gain, local):
    x = first.sum(axis=1)
    mixed = []
    for c in np.flatnonzero(s.ring_size == 5):
        h, k = np.nonzero(s.homes == c)
        a, b = x[h, k], x[h, k - 1]
        if not (a * b < 0).any() or any(local[i] != gain for i in h[a * b < 0]):
            raise ValueError("Missing sign comparison")
        mixed.append(int(sum(a * b < 0)))
    return mixed
