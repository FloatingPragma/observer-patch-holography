"""Read the separation cost from two coherent contacts. Withhold later records."""

from dataclasses import dataclass
from math import acos, asin, cos, pi, sin, sqrt

import numpy as np

from ..reader import Band
from .reader import angle, detector_metric


@dataclass(frozen=True)
class Response:
    population: Band
    amplitude: Band

    def singles(self):
        """One neutral pair with no unobserved tag on return to the same home."""
        g, b = self.population, self.amplitude
        return _unit(2 * (g.low - b.high**2), 2 * (g.high - b.low**2))


def _unit(low, high):
    low, high = max(0, float(low) - 1e-12), min(1, float(high) + 1e-12)
    if low > high:
        raise ValueError("Incompatible with a probability")
    return Band(low, high)


def response(zero, received, error=0.0):
    """Read the response to a population pulse and to an orthogonal pulse.

    The first two columns of the received table suffice. The second launch
    is orthogonalized against the first using a local comparison.
    """
    whiten, delta = detector_metric(zero, received, error)
    c = float(zero[1, 0])
    largest = abs(c) + error
    if largest >= 1:
        raise ValueError("Cannot separate launch settings")
    smallest = max(0, abs(c) - error)
    noise = np.linalg.norm(whiten, 2) * sqrt(3) * error + 1e-12

    def length(column, radius, low=1.0, high=1.0):
        norm = np.linalg.norm(whiten @ column)
        return _unit(float((norm - radius) / (high * sqrt(1 + delta))),
                     float((norm + radius) / (low * sqrt(1 - delta))))

    return Response(
        length(received[:, 0], noise),
        length(received[:, 1] - c * received[:, 0], 3 * noise,
               sqrt(1 - largest**2), sqrt(1 - smallest**2)),
    )


def _overlap(a, b):
    return _unit(max(a.low, b.low), min(a.high, b.high))


@dataclass(frozen=True)
class Calibration:
    clock: Band
    mixing: Band
    separation: Band

    @property
    def cost(self):
        """Separation phase per conversion radian on the initial branches."""
        return Band(self.separation.low / self.clock.high,
                    self.separation.high / self.clock.low)

    def predict(self, visits):
        """Predict later counts, including the probability of single occupancy."""
        if type(visits) is not int or visits < 1:
            raise ValueError("Need a positive contact count")
        mix, phase = self.mixing, self.separation
        a, b = sum(mix) / 2, sum(phase) / 2
        bright, split = 1, 0
        for _ in range(visits):
            split *= np.exp(-1j * b)
            bright, split = (cos(a) * bright - 1j * sin(a) * split,
                             cos(a) * split - 1j * sin(a) * bright)
        # Each gate's operator error is bounded by the angular error.
        # The first field phase acts on an empty separated component.
        radius = (visits * (mix.high - mix.low) + (visits - 1) * (phase.high - phase.low)) / 4
        pair = (1 - bright) / 2
        return Response(_unit(pair.real - radius, pair.real + radius),
                        _unit(abs(pair) - radius, abs(pair) + radius))


def calibrate(zero, once, twice, error=0.0):
    """Same visit repeated, without an intermediate field record.

    Require the first half turn of the clock, the hopping rotation and
    the separation phase. The measured amplitude checks the population fit.
    """
    clock = angle(zero, once, error)
    one = response(zero, once, error)
    p = _overlap(one.population, one.amplitude)
    if p.low <= 0 or p.high >= 1 or clock.low <= 0:
        raise ValueError("One contact unresolved")
    mixing = Band(2 * asin(sqrt(p.low)), 2 * asin(sqrt(p.high)))
    values = [4 * v * (1 - v) for v in p]
    top = 1.0 if p.low <= 0.5 <= p.high else max(values)
    scale = _unit(min(values), top)
    two = response(zero, twice, error)
    g, r = two.population, two.amplitude
    if scale.low <= 0 or g.low <= 0 or r.low <= 0:
        raise ValueError("Return unresolved")
    square = _unit(g.low / scale.high, g.high / scale.low)
    half = _overlap(Band(sqrt(square.low), sqrt(square.high)),
                    _unit(r.low / scale.high, r.high / scale.low))
    return Calibration(clock, mixing, Band(2 * acos(half.high), 2 * acos(half.low)))


@dataclass(frozen=True)
class Separation:
    imbalance: Band
    electric: Band
    withheld_amplitude: Band


def split_phases(clock, base, shifted):
    imbalance = (shifted - base).scale(2)
    electric = base - imbalance

    def cost(phase):
        if phase.high < 0:
            raise ValueError("Outside nonnegative costs")
        return Band(max(0, phase.low) / clock.high, phase.high / clock.low)

    both = shifted.scale(2) - base
    if both.low < 0 or both.high > pi:
        raise ValueError("Two side visits may cross the branch")
    return cost(imbalance), cost(electric), both


def distinguish(calibration, side):
    """Insert one fresh side visit. Predict the result with two side visits.

    All rates are per conversion radian. Electric includes the factor q^2/2.
    No charges, pulse lengths or geometry enter this inversion.
    """
    a = calibration.mixing
    if a.low <= 0 or a.high >= pi / 2:
        raise ValueError("Need a resolved weak exchange")
    product = Band(sin(a.low)**2 / 4, sin(a.high)**2 / 4)
    stay = Band(cos(a.high / 2), cos(a.low / 2))
    r = side.amplitude
    # r^2/[p(1-p)]^2 = (1-c)^4 + 8c(1+c^2) cos^2(L/2).
    # Separate numerator and denominator bounds since c occurs in both.
    bottom = ((r.low / product.high)**2 - (1 - stay.low)**4)
    top = ((r.high / product.low)**2 - (1 - stay.high)**4)
    half = _unit(bottom / (8 * stay.high * (1 + stay.high**2)),
                 top / (8 * stay.low * (1 + stay.low**2)))
    shifted = Band(2 * acos(sqrt(half.high)), 2 * acos(sqrt(half.low)))
    imbalance, electric, both = split_phases(calibration.clock, calibration.separation, shifted)
    lo, hi = stay.low**2, stay.high**2
    expected = _unit(
        product.low * sqrt((1 - hi)**4 + 8 * lo * (1 + lo**2) * cos(both.high / 2)**2),
        product.high * sqrt((1 - lo)**4 + 8 * hi * (1 + hi**2) * cos(both.low / 2)**2),
    )
    return Separation(imbalance, electric, expected)
