"""Identify both endpoint responses and an unknown gain from the first two deliveries."""

from fractions import Fraction as Q
import numpy as np


def columns(s):
    # The conflicts are between homes with a common neighbour.
    colours = []
    for h in range(s.n_homes):
        used = {colours[g] for g in s.across[s.across[h]].ravel() if g < h}
        colours.append(next(i for i in range(7) if i not in used))
    return np.array(
        [[1 if k == 0 or not c & k else -1 for c in colours] for k in (0, 1, 2, 4)],
        dtype=np.int8,
    )


def outside(s, i, j):
    mask = np.ones(s.n_homes, dtype=np.int8)
    for h, g in ((i, j), (j, i)):
        mask[next(k for k in s.across[h] if k != g)] = -1
    return mask


def fit(first, lane, peer, back):
    """Only incoming words at the two stations. Use no second readings elsewhere."""
    total = first.sum(axis=(1, 2))
    direct = first[:, :, lane].sum(axis=1)
    sign = np.sign(peer[:, 0, 0, back])
    reply = sign * peer[:, 1, :, back].sum(axis=1)
    if not direct.all() or not sign.all():
        raise ValueError("Missing signal")
    # Divide by the nonzero shared input. The intercept gives minus the gain.
    x = [Q(int(p), int(d)) for p, d in zip(total, direct, strict=True)]
    y = [Q(int(p), int(d)) for p, d in zip(reply, direct, strict=True)]
    other = next((k for k, v in enumerate(x) if v != x[0]), None)
    if other is None:
        raise ValueError("No second direction")
    slope = (y[other] - y[0]) / (x[other] - x[0])
    gain = slope * x[0] - y[0]
    if (
        gain <= 0
        or gain.denominator != 1
        or slope <= 0
        or any(slope * v - gain != w for v, w in zip(x, y, strict=True))
    ):
        raise ValueError("Inconsistent local response")
    return int(gain), slope / (2 * gain)


def pair(left, k, right, j):
    g, h = fit(left[:, 0], k, right, j)
    l, r = fit(right[:, 0], j, left, k)
    if g != l:
        raise ValueError("Unequal gains")
    return g, h, r


def measure(s, books, two):
    h, k = s.sides()
    gain = None
    rates = np.empty_like(s.across, dtype=object)
    for n, (i, a) in enumerate(zip(h, k, strict=True)):
        j, b = s.across[i, a], s.back[i, a]
        g, x, y = pair(books[:, :, i], a, books[:, :, j], b)
        if n == 0:
            gain = g
            if (g, x, y) != pair(two[:, :, i], a, two[:, :, j], b):
                raise ValueError("Two exposures disagree")
        if gain != g:
            raise ValueError("Different gains")
        rates[i, a] = x
        rates[j, b] = y
    if np.any(rates != rates[:, :1]):
        raise ValueError("Inconsistent incident rates")
    return gain, rates[:, 0]
