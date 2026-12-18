"""Local number response from opposite phase pulses on one resolved colour mode."""

from dataclasses import dataclass
from math import asin, pi, sin, sqrt

import numpy as np

from ..cell import weights
from ..conversion import empty_reading
from ..reader import Band
from ..sector import Law, Pair


@dataclass(frozen=True)
class Samples:
    # Each entry is half the mean count, bounded between zero and one.
    plus: np.ndarray
    minus: np.ndarray
    spectator: float


def probabilities(plan, step=0.025, length=16384):
    """Repeated copies. Apply +pi/4 or -pi/4 times N at the launch home.

    In the rotated number basis the pulse prepares vacuum plus one pair.
    Only the coincident return and the two local number marginals enter.
    """
    field = plan.audit()
    homes = plan.circuit.active
    n, x = len(homes), homes.index(plan.origin)
    pair = Pair(Law(), "colour", n, closed=False, background=field)
    values, vectors = np.linalg.eigh(pair.h.toarray())
    i = n * x + x
    # Retain both occurrences of the double count in the two marginals.
    local = np.r_[np.arange(n) + n*x, np.arange(n)*n + x]
    k = weights()["colour"][0]
    energy = sqrt(1 + k*k)
    axis, turn = k / energy, 1 / energy
    result = np.empty((2, length))
    for start in range(0, length, 256):
        stop = min(start + 256, length)
        times = step * np.arange(start, stop)
        coeff = vectors[i] * np.exp(-1j * np.outer(times, 2 * energy + values))
        near = coeff @ vectors[local].T
        for row, sign in enumerate((1, -1)):
            empty = (1 + sign * 1j * axis) / sqrt(2)
            launch = sign * 1j * turn / sqrt(2)
            population = np.sum(abs(launch * near)**2, axis=1)
            coherence = (empty.conjugate() * launch * near[:, x]).real
            result[row, start:stop] = (
                1 - axis + axis * population - 2 * turn * coherence
            ) / 2
    return Samples(*result, empty_reading("weak", step))


@dataclass(frozen=True)
class Detection:
    step: Band
    frequency: Band
    score: float
    leakage: float
    minimum_weight: float


def detect(plan, samples, calibration, error=0.0, *, centre=0.1325, width=0.005):
    """Bound the positive spectral weight in a fixed band using finite counts.

    Assumes identical elementary releases on one generator, a short
    calibration pulse, and the colour path with background 0 or +/-1.
    The input contains neither eigenvalues nor propagation times.
    """
    if abs(plan.audit()) > 1:
        raise ValueError("Different spectral range required")
    homes = len(plan.circuit.active)
    a, b = samples.plus, samples.minus
    if not (a.ndim == 1 and a.shape == b.shape and len(a) >= 2
            and np.all((0 <= a) & (a <= 1)) and np.all((0 <= b) & (b <= 1))
            and 0 <= error < samples.spectator < 1 and 0 < width < centre < pi - width):
        raise ValueError("Invalid response, clock or frequency window")
    idle = calibration.colour.spectator
    active = calibration.weak.spectator
    if idle.high * sqrt(samples.spectator + error) >= 1:
        raise ValueError("Unresolved spectator pulse")
    # asin(E sqrt(p))/E increases in E on the first rising arc.
    step = Band(asin(idle.low * sqrt(samples.spectator - error)) / idle.low,
                asin(idle.high * sqrt(samples.spectator + error)) / idle.high)
    j = calibration.colour.hopping
    bottom = 2 * active.low - 4 * j.high
    top = (2 * active.high + 4 * j.high + calibration.imbalance.high
           + 4 * (homes - 1) * calibration.electric.high)
    if homes < 2 or bottom <= 0 or step.high * top >= pi:
        raise ValueError("Cannot exclude spectral aliases")
    band = Band((centre - width) / step.high, (centre + width) / step.low)
    indices = np.arange(len(a))
    kernel = 4 * (1 - indices / len(a)) * np.sin(indices * centre) / len(a)
    score = float(kernel @ (b - a))
    floor = score - 2 * error * float(sum(abs(kernel))) - 1e-10
    leakage = min(1.0, 1 / (len(a) * sin(width / 2))**2)
    strength = max(0.0, floor) * active.low**2
    return Detection(step, band, score, leakage, max(0.0, strength - leakage))
