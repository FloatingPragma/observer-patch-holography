"""Hinge Votes. Predict all three replies and measure the changing response by direction."""

from dataclasses import dataclass
from flint import fmpq as Q
import numpy as np


def contacts(s, home, records):
    """Align the three other receivers by cyclic order and the first signed delivery."""
    lanes = []
    for k, j in enumerate(s.across[home]):
        side = int(s.back[home, k])
        cross = (k + side + 1 - np.arange(3)) % 3
        y = records[:, j, cross, side]
        lanes.append(y * int(np.sign(y[0, 0])))
    return records[:, home], np.stack(lanes, axis=2)


def correct(incoming, outgoing):
    """Coordinate median on aligned triples. Arguments contain rational readings."""
    return np.sort(incoming + outgoing, axis=1)[:, 1]


def det(a, b, c):
    return sum(a * (np.roll(b, 1) * np.roll(c, -1) - np.roll(b, -1) * np.roll(c, 1)))


def weight(s):
    return Q(3, 2) + s * s


@dataclass
class Directions:
    u: np.ndarray
    v: np.ndarray
    c: np.ndarray

    def change(self, direction):
        """Uses neither of the last two balance increments."""
        divisor = det(direction, self.v, self.c)
        if not abs(divisor) > 0:
            return None
        return -det(direction, self.v, self.u) / divisor

    def excludes(self, direction):
        return bool(abs(det(direction, self.v, self.u)) > 0)


def directions(x, previous, current, old):
    # x contains three successive groups j-1, j, j+1.
    if not old > 0:
        raise ValueError("Earlier square unresolved")
    a, b = x[0].sum(axis=1), x[2].sum(axis=1)
    q = previous * weight(old)
    u = q + a + b - 3 * previous
    v = np.roll(current, 1) - np.roll(current, -1)
    c = previous * (2 * old) - (q - a) / old
    return Directions(u, v, c)


def predict(x, y):
    """Prefixes through j+1 only. Indices in the text start at one."""
    if len(x) != len(y) or len(y) < 3:
        raise ValueError("Missing comparisons")
    initial = 5 * sum(y[0, :, 0] ** 2)
    s = 1 + ((x * x - y * y).sum(axis=(1, 2))).cumsum() / initial
    old, now, new = s[-3:]
    previous = x[-3, :, 0] + y[-2, :, 0]
    current = x[-2, :, 0] + y[-1, :, 0]
    basis = directions(x[-3:], previous, current, old)
    q = basis.u + basis.v * (now * new) + basis.c * (new - old)
    return (q / weight(new))[:, None] - x[-1], basis, new - old


def launch_ratio(q, a):
    """The first sum identifies all three opposite magnitudes."""
    if len(q) != 3 or len(a) != 3 or any(v not in (2, 3) for v in q):
        raise ValueError("Invalid launch")
    total = sum(v * v for v in q)
    for signs in (-3, -1, 1, 3):
        other = []
        known = 0
        for v, x in zip(q, a, strict=True):
            diff = x - signs * v
            if abs(diff) == 1:
                other.append(5 - v)
                known += diff * (5 - 2 * v)
            elif diff != 0:
                break
        else:
            if abs(signs - known) <= 3 - len(other):
                return 1 + Q(1, 5) * sum(v * v - (5 - v) ** 2 for v in other) / total
    raise ValueError("Inconsistent first sum")


def infer(q, sums, ratios, initial):
    """No per-side readings, power, or gain after the initial calibration."""
    b = np.roll(q, 1) - np.roll(q, -1)
    c = 2 * q
    history = []
    calibrated = False
    if initial is None:
        s = launch_ratio(q, sums[0])
        history.append(s)
        t = (sums[0] + b * s) * s / weight(s)
        b, c = np.roll(t, 1) - np.roll(t, -1) + c, 2 * t - b
        sums = sums[1:]
    for a, d in zip(sums, ratios, strict=True):
        if not sum(abs(d)) > 0:
            return history, calibrated, "no direction"

        def wedge(f):
            return np.roll(d, 1) * np.roll(f, -1) - np.roll(d, -1) * np.roll(f, 1)

        den = wedge(b)
        k = max(range(3), key=lambda i: abs(den[i]).lower().fmpq())
        if abs(den[k]) > 0:
            s = -wedge(a)[k] / den[k]
        elif not history:
            s = (sum(a) / initial - Q(3, 2)).sqrt()
            calibrated = True
        else:
            return history, calibrated, "rank"
        if not s.is_finite() or not s.rad() < Q(1, 10**6):
            return history, calibrated, "width"
        history.append(s)
        t = (a + b * s) * s / weight(s)
        b, c = np.roll(t, 1) - np.roll(t, -1) + c, 2 * t - b
    return history, calibrated, "complete"
