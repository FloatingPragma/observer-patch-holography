"""Inference from occupation contrasts and conversion counts only."""

from dataclasses import dataclass
from math import acos, sqrt

import numpy as np

from ..conversion import oscillation, root, times
from ..reader import Band
from ..wilson.reader import second_moment


@dataclass(frozen=True)
class Measurement:
    shift: Band
    kinetic_rms: Band
    addition: Band


def trace(records, error):
    """Three perpendicular axes at the same origin. Accept independent rotations."""
    if len(records) != 3 or len({len(r.clock) for r in records}) != 1:
        raise ValueError("Need three matched directions")
    n = len(records[0].clock)
    if not (6 <= n <= 64 and 0 <= error < 0.1):
        raise ValueError("Invalid record length or error")
    exposures = []
    for r in records:
        if len(r.parity) != n or not all(0 <= p <= 1 for p in r.clock + r.parity):
            raise ValueError("Invalid count probabilities")
        strength, phase = oscillation(r.clock[2], r.clock[5], 1, error + 1e-12)
        exposures.append(times(root(strength), phase).scale(1 / 3))
    step = Band(max(e.low for e in exposures), min(e.high for e in exposures))
    p = np.sum([r.parity for r in records], axis=0) / 2
    radius = 1.5 * (error + 1e-12)
    if np.max(p) > 1 + radius:
        raise ValueError("Incompatible directional responses")
    return p, radius, step


def low_mode(series, radius, step):
    """Upper bound on the lowest frequency from a positive trigonometric filter."""
    n = (len(series) - 1) // 2
    coefficients = n + 1 - abs(np.arange(-n, n+1))
    window = np.convolve(coefficients, coefficients)
    window = window / window.sum()
    indices = np.arange(-2*n, 2*n+1)
    cosines = np.r_[1., 1 - 2*series]
    denominator = float(window @ cosines[abs(indices)])
    numerator = float(window @ cosines[abs(indices+1)])
    if denominator <= 2*radius:
        raise ValueError("Low-frequency window unresolved")
    ratio = (numerator - 2*radius) / (denominator + 2*radius)
    if not 0 < ratio <= 1:
        raise ValueError("Unresolved or inconsistent low-frequency moment")
    return acos(ratio) / (2 * step.low)


def read(active, erased, error):
    """Only for a common launch distribution, kinetic operator and clock unit."""
    signal, delta, step = trace(active, error)
    baseline, noise, reference = trace(erased, error)

    def power(p, e, interval):
        m = second_moment(p, e)
        return Band(m.low / interval.high**2, m.high / interval.low**2)

    kinetic = power(baseline, noise, reference)
    change = power(signal, delta, step) - kinetic
    if change.high < 0:
        raise ValueError("Incompatible subtraction")
    shift = root(Band(max(change.low, 0), change.high))
    edge = low_mode(baseline, noise, reference)
    return Measurement(shift, root(kinetic), Band(shift.low, sqrt(change.high + edge**2)))
