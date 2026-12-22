"""An alternative allocation at an odd contact, using the current two reports only."""

import math

import numpy as np
from scipy.special import erfc

from ..electric_response.records import Panel

# Model units. The opening mean and half-difference have variance three.
SIGMA = math.sqrt(3)
PULSES = {"work": 0, "positive": 1, "negative": -1}
QUIET = tuple(
    (level, 301000 + 1000 * k + level)
    for level, n in ((1, 8), (2, 12))
    for k in range(n)
)


def advance(loads, layers, lo, hi):
    """Use early contact order and a vector comparison in the Collider run."""
    o, z = (lo + hi) / 2, (lo - hi) / 2
    tail = erfc(abs(z) / math.sqrt(6))
    coin = np.empty(len(lo), dtype=np.uint8)
    for ids, left, right, _, _ in layers[0]:
        a, b = loads[left].astype(int), loads[right].astype(int)
        s = np.sign(b - a)
        threshold = np.exp(-np.maximum(0, 1 + s * o[ids]) / 3)
        move = (s * z[ids] > 0) & (tail[ids] < threshold)
        coin[ids] = np.where(move, s > 0, a > b)
        total = a + b
        x = total // 2 + (total & coin[ids])
        loads[left], loads[right] = x, total - x
    return coin


def replay(loads, layers, lo, hi):
    """Use late contact order and the tail probability for each proposed gain."""
    coin = np.zeros(len(lo), dtype=np.uint8)
    for ids, left, right, _, _ in layers[1]:
        for e, i, j in zip(ids, left, right, strict=True):
            a, b = int(loads[i]), int(loads[j])
            if abs(a - b) == 1:
                s = b - a
                x, y = float(lo[e]), float(hi[e])
                proposal = math.erfc(s * (x - y) / math.sqrt(24))
                cost = (s * (x + y) + 2) / 6
                if proposal < math.exp(-max(cost, 0.0)):
                    a, b = b, a
                coin[e] = int(a > b)
            else:
                a = b = (a + b) // 2
            loads[i], loads[j] = a, b
    return coin


class WorkPanel(Panel):
    def expected_winner(self, x, y):
        """Check the committed endpoints independently against the raw packets."""
        s = np.sign(y - x)
        margin = erfc(s * self.contrast / math.sqrt(6)) - np.exp(
            -np.maximum(s * self.opening + 1, 0) / 3
        )
        if not np.all(np.isfinite(margin)) or np.any(abs(margin[self.odd]) < 1e-11):
            raise ArithmeticError("Unresolved work comparison")
        return np.where(margin < 0, s, -s)
