"""Inference from public frequencies. No law parameters, addresses or service times."""

from dataclasses import dataclass
from itertools import product
from math import atan2, hypot, isfinite, log, sqrt


@dataclass(frozen=True)
class Comparison:
    # First pulse prepares the antisymmetric on-site pair. The other four
    # interfere it with the separated pair, in the order +1, -1, +i, -i.
    split: tuple[float, float, float, float, float]
    x_plus: float
    y_plus: float

    def __post_init__(self):
        if len(self.split) != 5 or not all(0 <= p <= 1 for p in (*self.split, self.x_plus, self.y_plus)):
            raise ValueError("Expected seven outcome frequencies")


@dataclass(frozen=True)
class Band:
    low: float
    high: float

    def __post_init__(self):
        if not (isfinite(self.low) and isfinite(self.high) and self.low <= self.high):
            raise ValueError("Invalid interval")

    def __iter__(self):
        return iter((self.low, self.high))

    def __add__(self, other):
        return Band(self.low + other.low, self.high + other.high)

    def __sub__(self, other):
        return Band(self.low - other.high, self.high - other.low)

    def scale(self, factor):
        a, b = self.low * factor, self.high * factor
        return Band(min(a, b), max(a, b))


def envelope(values):
    values = tuple(values)
    return Band(min(values), max(values))


def radius(shots, events, alpha=0.01):
    """Simultaneous Hoeffding radius for independent releases within each setting."""
    if not (shots > 0 and events > 0 and 0 < alpha < 1):
        raise ValueError("Invalid count or risk budget")
    return sqrt(log(2 * events / alpha) / (2 * shots))


def angle(x, y):
    """Mean hands X and Y. The preparation promises the first positive half-turn."""
    if y.low <= 0:
        raise ValueError("Clock absent or half-turn unresolved")
    return envelope(atan2(b, a) for a, b in product(x, y))


def phase(x_plus, y_plus, error=0.0):
    if not (0 <= x_plus <= 1 and 0 <= y_plus <= 1 and 0 <= error <= 1):
        raise ValueError("Invalid clock record")
    return angle(
        Band(x_plus - 0.5 - error, x_plus - 0.5 + error),
        Band(y_plus - 0.5 - error, y_plus - 0.5 + error),
    )


def infer(report, error=0.0):
    """Return hopping and separation cost per clock radian, including sign.

    Assumes one common exposure for the five preparations, with an advance
    strictly between zero and one full turn of the two-level oscillation.
    """
    clock = phase(report.x_plus, report.y_plus, error)
    p, xp, xm, yp, ym = (
        Band(max(0, v - error), min(1, v + error)) for v in report.split
    )
    if p.low <= 0:
        raise ValueError("No resolved transfer")
    for pos, neg in ((xp, xm), (yp, ym)):
        if pos.low + neg.low > 1 + 1e-10 or pos.high + neg.high < 1 - 1e-10:
            raise ValueError("Incompatible complementary probes")
    ratio = envelope(2 * d / prob for d, prob in product(xp - xm, p))
    endpoints = [hypot(4, r) for r in ratio]
    if ratio.low <= 0 <= ratio.high:
        endpoints.append(4)
    gap = envelope(endpoints)
    if p.low > (4 / gap.low) ** 2 + 1e-10:
        raise ValueError("Transfer exceeds visibility")
    cos_term = envelope(4 * d / g for d, g in product(ym - yp, gap))
    advance = angle(cos_term, p.scale(2)).scale(2)
    rate = envelope(a / c for a, c in product(advance, clock))
    hop = envelope(v / g for v, g in product(rate, gap))
    cost = envelope(r * h for r, h in product(ratio, hop))
    return Calibration(hop, cost, rate, envelope(4 / g for g in gap))


@dataclass(frozen=True)
class Calibration:
    hop: Band
    cost: Band
    rate: Band
    mixing: Band


def resolve(colour, weak):
    """Under centre gauging only, invert D_C = U + 2k and D_W = U + 9k/2."""
    imbalance = colour.scale(9 / 5) - weak.scale(4 / 5)
    electric = (weak - colour).scale(2 / 5)
    return imbalance, electric
