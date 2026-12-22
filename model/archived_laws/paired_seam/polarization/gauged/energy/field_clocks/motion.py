"""Reserve the two observed quadratures of a freely changing circulation."""

from math import ceil, log

import numpy as np

from .....reader import Band
from .reader import LABELS


CHECKS = 2**72
TICK_BOUND = .0125
READ_ERROR = .02


def score(h, ticks):
    """The launch is the positive superposition of labels 0 and 4."""
    if h.shape != (LABELS, LABELS) or not np.isrealobj(h):
        raise ValueError("Expected the real circulation block")
    values, u = np.linalg.eigh(h)
    gram = np.linalg.norm(u.T @ u-np.eye(LABELS))
    residual = np.linalg.norm(h @ u-u*values)
    if (ticks <= 0 or ticks > 65536 or max(abs(values)) > 2
            or gram > 1e-12 or residual > 1e-12):
        raise ArithmeticError("Unresolved evolution")
    y = u @ (np.exp(-1j*values*ticks)*(u[0]+u[4])/np.sqrt(2.))
    z = 2*y[0].conjugate()*y[4]
    return np.array([z.real, z.imag])


def leakage(homes, ticks):
    """Bound the loss in amplitude, counting every failed check."""
    return (TICK_BOUND*ticks*900*homes)**2/(2*CHECKS)


def forecast(model, ticks, homes):
    error = 2*(ticks*model.norm_error()+leakage(homes, ticks)+1e-6)
    return [Band(float(max(-1., v-error)), float(min(1., v+error)))
            for v in score(model.centre, ticks)]


def compare(first, second):
    """Largest guaranteed separation along an axis. The axes use separate copies."""
    return max(0., *(max(a.low-b.high, b.low-a.high)
                     for a, b in zip(first, second, strict=True)))


def observed(held, ticks, n):
    error = 2*(leakage(n, ticks)+1e-6)
    return [Band(float(max(-1., v-error)), float(min(1., v+error))) for v in score(held, ticks)]


def trial_count(risk=.005):
    # Two axes on the changed appointment and on both reference appointments.
    return ceil(2*log(12/risk)/READ_ERROR**2)


def mean(counts):
    """Three outcomes per trial. Combine all releases, including failures."""
    if (len(counts) != 4 or any(type(v) is not int or v < 0 for v in counts)
            or sum(counts) < trial_count()):
        raise ValueError("Need plus, minus, other and failed counts")
    plus, minus, _, _ = counts
    value = (plus-minus)/sum(counts)
    return Band(max(-1., value-READ_ERROR), min(1., value+READ_ERROR))


def appointment(factor, ticks):
    """Book a reading on the original preparation to the nearest 1/256 tick."""
    shifts = factor.scale(ticks)
    if not 0 < shifts.low <= shifts.high <= 65536:
        raise ValueError("Appointment outside the comparison window")
    return round(128*sum(shifts))/256


def retime(readings, factor, ticks, n):
    """Predict the late scores directly from two earlier signed frequencies."""
    shifts = factor.scale(ticks)
    at = appointment(factor, ticks)
    if len(readings) != 2 or any(x.low < -1 or x.high > 1 for x in readings):
        raise ValueError("Missing or invalid score")
    error = (4*max(at-shifts.low, shifts.high-at)
             + 2*(leakage(n, ticks)+leakage(n, at)))
    return [Band(max(-1., x.low-error), min(1., x.high+error)) for x in readings]


def possible_reports(h, ticks, n):
    """Include finite checking, evolution error and every in-tolerance fitted mean."""
    return [Band(max(-1., x.low-2*READ_ERROR), min(1., x.high+2*READ_ERROR))
            for x in observed(h, ticks, n)]
