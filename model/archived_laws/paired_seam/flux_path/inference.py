"""Forecast the withheld signs from two local calibrations and the clock sums."""

from dataclasses import dataclass
from math import cos, pi, sqrt

import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from ..cell import weights
from ..path import times_from_totals
from ..reader import Band
from .release import Signs, partition


def slopes(field, charge, modulus=13):
    """Electric costs per intervening link, in units of the link coefficient."""
    h = modulus // 2

    def price(delta):
        return (((field + delta + h) % modulus - h)**2 - field**2) / 2

    return price(charge), price(-charge)


def operator(n, field, hopping, imbalance, electric):
    """Independent derivation on the two ordered lists, without link registers."""
    step = diags([np.ones(n - 1), np.ones(n - 1)], (-1, 1))
    kinetic = kron(eye(n), step) - kron(step, eye(n))
    pos, neg = slopes(field, weights()["colour"][1])
    i, j = np.indices((n, n))
    length = pos * np.maximum(j - i, 0) + neg * np.maximum(i - j, 0)
    cost = imbalance * (i != j) + electric * length
    return (hopping * kinetic + diags(cost.ravel())).tocsr()


def _middle(band):
    return sum(band) / 2


def _width(band):
    return (band.high - band.low) / 2


@dataclass(frozen=True)
class Prediction:
    stop: Band
    centre: Signs
    error: float

    def bound(self, event):
        p = getattr(self.centre, event)
        return Band(max(0, p - self.error), min(1, p + self.error))


def predict(plan, clock, calibration, error=0.0):
    field = plan.audit()
    if abs(field) > 1:
        raise ValueError("The error bound requires nonnegative field increments")
    homes = plan.circuit.active
    n, i = len(homes), homes.index(plan.origin)
    modes = weights()["colour"][2]
    rates = calibration.weak.spectator, calibration.colour.spectator
    if not 0 <= error <= 1 or not 0 <= clock.active_sum <= n or not 0 <= clock.spectator <= 1:
        raise ValueError("Invalid clock record")
    windows = times_from_totals(clock.baseline(n), clock.spectator, modes, n, rates, 6, error)
    if len(windows) != 1:
        raise ValueError("No unique clock comparison within the declared range")
    stop = windows[0]
    bands = calibration.colour.hopping, calibration.imbalance, calibration.electric
    if min(b.low for b in bands) <= 0:
        raise ValueError("Unresolved rates")
    j, u, k = map(_middle, bands)
    dj, du, dk = map(_width, bands)
    h = operator(n, field, j, u, k)
    start = np.zeros(n * n)
    start[i * n + i] = 1
    amplitudes = expm_multiply(-1j * _middle(stop) * h, start)
    outcomes = partition(abs(amplitudes.reshape(n, n))**2)
    # Along the nominal trajectory ||H psi|| <= 2j and ||T psi|| <= 4.
    # Positivity of both costs bounds ||V_field psi|| by 6j/k, independent
    # of the path length. Duhamel first at the true stop, then shift the stop.
    radius = stop.high * (4 * dj + du + 6 * j * dk / k) + 2 * j * _width(stop)
    return Prediction(stop, outcomes, min(1.0, radius + 1e-10))


@dataclass(frozen=True)
class Edge:
    limiting_pair: Band
    lowest_finite: Band
    margin: float


def threshold(plan, calibration):
    """Bound the bottom of the number response. All inputs in conversion units."""
    if abs(plan.audit()) != 1:
        raise ValueError("Need the field-reversing preparation")
    j = calibration.colour.hopping
    u, k = calibration.imbalance, calibration.electric
    # Positive quadratic form across the coincident and adverse sectors.
    a, b = 2 * j.low - u.high, 2 * j.low + 4 * k.low
    margin = a * b - 4 * j.high**2
    if min(j.low, u.low, k.low, a, margin) <= 0:
        raise ValueError("A lower bound at the free edge has not been established")
    common = calibration.weak.spectator.scale(2)
    limit = common + u - j.scale(4)
    m = len(plan.circuit.active) // 2
    upper = common.high + u.high - 4 * j.low * cos(pi / (m + 1))
    return Edge(limit, Band(limit.low, upper), margin)


def zero_field_floor(calibration):
    """Uniform lower bound on the same pair response without a background."""
    j = calibration.colour.hopping.high
    u, k = calibration.imbalance.low, calibration.electric.low
    delta = min(u + 2*k - 2*j, u + 4*k - 4*j)
    return 2 * calibration.weak.spectator.low + (delta - sqrt(delta**2 + 32*j*j)) / 2


def screening_trial(plan, calibration):
    """Upper bound by a four-carrier trial in a different conserved sector."""
    if plan.audit() != -1:
        raise ValueError("The chosen orientations screen the negative background")
    distance = len(plan.circuit.active) - 1
    # At the first home the two duals have charge -2 + 3 = 1.
    # At the last, both fundamentals give -1. The active links read zero.
    creation = (calibration.colour.spectator + calibration.weak.spectator).scale(2)
    return creation + calibration.imbalance.scale(4) - calibration.electric.scale(distance / 2)
