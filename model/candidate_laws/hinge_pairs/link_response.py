"""On each contact infer two local gains without giving either observer the panel."""

from fractions import Fraction as Q
from math import isqrt
import numpy as np


def side(words, lane, gain):
    """Report one home, over the complete set of exposures."""
    if words.shape[1:] != (3, 3, 3) or gain <= 0 or len(words) == 0:
        raise ValueError("Three complete external groups required")
    first = words[:, 0, :, lane]
    signs = np.sign(first[:, 0])
    if not signs.all() or (signs[:, None] != np.sign(first)).any():
        raise ValueError("Orientation unknown")
    launch = abs(first).sum(axis=1)
    if np.any(launch != launch[0]):
        raise ValueError("Preparation changed")
    m = len(words)
    second = Q(int(words[:, 1].sum()), m * gain**2)
    third = Q(
        int((signs * words[:, 2].sum(axis=(1, 2))).sum()), m * gain**2 * int(launch[0])
    )
    return Q(int(launch[0]), gain), second, third


def solve(left, right):
    """Two summaries only. No relation between count and rate is assumed."""
    y, u, a = left
    x, v, b = right
    s, t = (3 - u / x) / 2, (3 - v / y) / 2
    if min(s, t) <= 0 or s + t >= Q(3, 2):
        raise ValueError("Outside the monotone region")
    delta = (a - b) / 6
    m = 6 - 4 * (s + t + delta)
    n = 1 - a + 4 * t * delta
    disc = m * m - 16 * n
    if disc < 0:
        raise ValueError("Nonreal response")
    z = Q(isqrt(disc.numerator), isqrt(disc.denominator))
    h = (z - m) / 8
    k = h - delta
    if z * z != disc or min(h, k) <= 0 or h >= t or k >= s:
        raise ValueError("No compatible rational rates")
    return h, k


def launch(first, gain, across, back):
    totals = abs(first[across, :, back]).sum(axis=2)
    if np.any(totals != totals[:, :1]) or np.any(totals % gain):
        raise ValueError("Inconsistent launch reports")
    return totals[:, 0] // gain


def predict(first, gain, rates, across, back):
    """Predict nine whole-sphere external sum readings from the first alone."""
    signs = np.sign(first[:, 0])
    q = launch(first, gain, across, back)

    def incoming(v):
        return (signs * v[across]).sum(axis=1)

    earlier, current = 3 * q, first.sum(axis=(1, 2))
    past, now = q, rates * current
    out = []
    for _ in range(9):
        incident = 2 * gain * incoming(now)
        later = incident + gain**2 * (6 * past - earlier)
        out.append(later)
        earlier, current = current, later
        past, now = now, incident * rates + gain**2 * past
    return np.stack(out)
