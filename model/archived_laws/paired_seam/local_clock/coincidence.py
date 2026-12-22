"""Second reader. Only two local counts per shot, with no detector rotations."""

from dataclasses import dataclass
from math import acos, cos, isfinite, sqrt

from ..reader import Band, envelope
from .return_map import split_phases


@dataclass(frozen=True)
class Readings:
    empty_once: float
    empty_twice: float
    first: float
    second: float
    receiver_twice: float
    third_home: float


@dataclass(frozen=True)
class Forecast:
    clock: Band
    imbalance: Band
    electric: Band
    fourth_home: Band


def _arc(low, high):
    lo, hi = max(-1, low - 1e-12), min(1, high + 1e-12)
    if lo > hi:
        raise ValueError("Incompatible phase")
    return Band(acos(hi), acos(lo))


def _coefficients(first, sides):
    # d = cos(2Js), h = cos(Js)^k. Both decrease with first on this branch.
    d = Band(sqrt(1 - 2 * first.high), sqrt(1 - 2 * first.low))
    h = Band(*(((1 + v) / 2)**(sides / 2) for v in d))
    a = Band((1 + d.low - (1 - d.low) * h.high**2) / 2,
             (1 + d.high - (1 - d.high) * h.low**2) / 2)
    b = Band(d.low * h.low, d.high * h.high)
    return a, b


def _phase(first, repeated, sides):
    a, b = _coefficients(first, sides)
    numerator = Band(repeated.low / first.high - a.high**2 - b.high**2,
                     repeated.high / first.low - a.low**2 - b.low**2)
    ratio = envelope(n / (2 * x * y) for n in numerator for x in a for y in b)
    return _arc(*ratio)


def forecast(readings, error=0.0):
    """Infer phases on their first half turns, with 0 < 2Js < pi/2."""
    if not 0 <= error <= 1:
        raise ValueError("Invalid error")
    error += 1e-12

    def observed(value, lower=0):
        if not isfinite(value) or not lower - 1e-12 <= value <= 1 + 1e-12:
            raise ValueError("Invalid count")
        return Band(max(lower, value - error), min(1, value + error))

    once = observed(readings.empty_once, -1)
    twice = observed(readings.empty_twice, -1)
    if once.high >= 1:
        raise ValueError("No clock contrast")
    clock = _arc((1 - twice.high) / (2 * (1 - once.low)) - 1,
                 (1 - twice.low) / (2 * (1 - once.high)) - 1)
    first = observed(readings.first)
    if first.low <= 0 or first.high >= 0.5 or clock.low <= 0:
        raise ValueError("Unresolved branch")
    if twice.low <= 0 <= twice.high:
        raise ValueError("Return contrast unresolved")
    # One extra marginal from the same two counts tests for an intervening
    # field reading. The coincidence rate alone admits a spurious cost.
    receiver = observed(readings.receiver_twice, -1)
    second = observed(readings.second)
    test = envelope((1 - 2 * p) * (v + c) - c * q
                    for p in first for q in second for c in twice for v in receiver)
    if not test.low <= 0 <= test.high:
        raise ValueError("Return lost coherence or used different settings")
    base = _phase(first, second, 0)
    shifted = _phase(first, observed(readings.third_home), 1)
    imbalance, electric, both = split_phases(clock, base, shifted)
    a, b = _coefficients(first, 2)
    cross = envelope(2 * x * y * cos(z) for x in a for y in b for z in both)
    low = first.low * (a.low**2 + b.low**2 + cross.low)
    high = first.high * (a.high**2 + b.high**2 + cross.high)
    return Forecast(clock, imbalance, electric, Band(max(0, low), min(1, high)))
