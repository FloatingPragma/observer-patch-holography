"""Choose and certify the contact turns. Fit no price or clock scale."""

from flint import acb, acb_mat, arb, ctx
import numpy as np
from scipy.optimize import brentq

from .. import run
from ..gap.reader import invert

STOPS = sorted(
    {2**j - k for j in range(16) for k in (0, 1)} | {32768 + j for j in range(1, 11)}
)
SHOTS = 131072
SITE = 13


def frequency(k):
    if len(k) != len(STOPS) or any(v < 0 or v > SHOTS for v in k):
        raise ValueError("Invalid book")
    bands = invert([[[v, SHOTS - v] for v in k]], STOPS, 0, absolute=0.055)
    return bands[0][0], bands[-1][1]


def threshold(angle):
    r = np.exp(-1 / 16)
    lap = np.zeros((20, 20), complex)
    for i, row in enumerate(run.layout()[0]):
        for j, phase in zip(row, run.twist(angle)[i], strict=True):
            g = (2 * r / (1 + r) if SITE in (i, j) else 1) / 3
            lap[i, i] += g
            lap[i, j] -= phase * g
    return 64 / np.sqrt((1 / r - r) * np.linalg.inv(lap)[SITE, SITE].real)


def setting(j):
    angle = brentq(lambda t: threshold(t) - j - 0.5, 0.0001, 0.08, xtol=1e-14)
    return int(round(angle * 10**9))


def certify(j, nanos):
    """Independent orientation from the ring lists. Certify the integer cut."""
    from ...duet_cycle.memory import RINGS

    if not 0 <= j < 32 or not 0 < nanos <= 80000000:
        raise ValueError("Out of range")
    forward = {(i, k) for ring in RINGS for i, k in zip(ring, ring[1:] + ring[:1])}
    with ctx.workprec(128):
        r = (-arb(1) / 16).exp()
        lap = acb_mat(20, 20)
        for i, row in enumerate(run.layout()[0]):
            for k in row:
                sign = int((i, k) in forward) - int((k, i) in forward)
                weight = (2 * r / (1 + r) if SITE in (i, k) else arb(1)) / 3
                lap[i, i] += weight
                lap[i, k] = -weight * acb(0, arb(sign * nanos) / 10**9).exp()
        entry = lap.inv()[SITE, SITE]
        if not (entry.imag.contains(0) and entry.real > 0):
            raise ValueError("Unresolved inverse")
        amount = 64 / ((1 / r - r) * entry.real).sqrt()
        if not abs(amount - j - arb(1) / 2) < arb("0.00001"):
            raise ValueError("Unresolved cut")
        return float(amount)


def search(base, measure):
    """The callback receives a setting and returns only the even counts at 5."""
    a, b = frequency(base)
    low, high = 0, 32
    while low < high:
        j = (low + high) // 2
        nanos = setting(j)
        certify(j, nanos)
        c, d = frequency(measure(nanos))
        if d < a:
            low = j + 1
        elif c > b:
            high = j
        else:
            break
    return low, high
