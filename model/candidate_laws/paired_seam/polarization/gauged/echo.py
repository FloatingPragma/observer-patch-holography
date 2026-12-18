"""A transfer echo with a reference, a local tilt and a neutral link comparison."""

from dataclasses import dataclass
from math import asin, isfinite, pi, sin, sqrt

import numpy as np

from ...cell import weights
from ...reader import Band
from .law import ANGLE, MEAN, ORDER


CLOCK = sqrt(weights()["colour"][0]**2 + 1)
RESIDUES = tuple(range(-(ORDER // 2), ORDER // 2 + 1))


def clock(step):
    """Minus Y outcome on the independent conversion bit."""
    if not 0 < 2*CLOCK*step < pi/2:
        raise ValueError("Clock off its first arc")
    return 0.5 + sin(2*CLOCK*step) / (2*CLOCK)


def elapsed(rate, error):
    if not 0 <= error < 1:
        raise ValueError("Invalid clock error")
    x = Band(rate-error, rate+error)
    if x.low <= 0.5 or 2*CLOCK*(x.high-0.5) >= 1:
        raise ValueError("Clock unresolved")
    return Band(*(asin(2*CLOCK*(v-0.5)) / (2*CLOCK) for v in x))


@dataclass(frozen=True)
class Instrument:
    source: int
    receiver: int
    spin: int
    kinetic_square: float
    contact: float
    second_derivative: float
    rate_squared: float
    local_error: float


def instrument(t, kappa, ceiling, source, receiver, spin=0):
    """Use bare wiring and upper bounds. The decoder never needs a charge label."""
    if not (isfinite(kappa) and isfinite(ceiling) and kappa >= 0 and ceiling >= 0
            and spin in (0, 1) and 0 <= source < t.shape[0]//2
            and 0 <= receiver < t.shape[0]//2 and receiver != source):
        raise ValueError("Invalid transfer comparison")
    i = 2*source + spin
    row = t.getrow(i)
    link = float(np.linalg.norm(row.data[row.indices//2 == receiver]))
    if not link:
        raise ValueError("No direct contact")
    hopping = float(abs(row.data[row.indices//2 != source]).sum())
    square = t @ t
    # The column norm of B^2 is invariant under link phases on the checked
    # graphs. Bound it at the upper end of the declared mixing range.
    kinetic = float(square[i, i].real)
    norm = sqrt(float(np.linalg.norm(square.getrow(i).data))**2
                + 2 * ceiling**2 * kinetic + ceiling**4)
    # Each link price lives in [0,2*MEAN]. Sum both creation and removal.
    bound = norm + 4*MEAN*kappa*hopping
    rate = ceiling**2 + float(abs(square).sum(axis=1).max())
    return Instrument(source, receiver, spin, kinetic, link, bound,
                      rate, bound + ceiling**2 + kinetic)


def tilt_band(mass, meter, step):
    """Minus Y reading with the launch mode full and opposite parity empty."""
    bias = meter.local_error * step**2
    centre = 0.5 + mass*step
    return Band(max(0., centre - bias), min(1., centre + bias))


def signed(count, error, duration, meter):
    if not (0 <= count <= 1 and 0 <= error < 1 and duration.low > 0):
        raise ValueError("Invalid tilt measurement")
    values = [(count-.5+e)/s for s in duration for e in (-error, error)]
    bias = meter.local_error * duration.high
    return Band(min(values)-bias, max(values)+bias)


def twist_band(p, trial, meter, step):
    """Forward four-arm probability, twisting the oriented link and the receiving home."""
    if p not in RESIDUES or trial not in RESIDUES or not 0 < step:
        raise ValueError("Invalid residue or gate")
    amplitude = 4 * abs(sin(ANGLE*(p-trial)/2)) * meter.contact
    ready = sqrt(max(0., 1-2*meter.rate_squared*step**2))
    radius = 2*meter.local_error*step
    low = step/4 * max(0., amplitude*ready - radius)
    high = step/4 * (amplitude + radius)
    return Band(low**2, min(1., high**2))


def guaranteed_error(meter, step):
    """Per-port radius for unique decoding even after errors move the centres."""
    match = twist_band(0, 0, meter, step)
    nearest = twist_band(1, 0, meter, step)
    return max(0., (nearest.low - match.high) / 4)


def decode(counts, error=0.):
    """Keep all compatible minima. No clock, kinetic matrix or input charge."""
    if (set(counts) != set(RESIDUES) or not 0 <= error < 1
            or not all(0 <= p <= 1 for p in counts.values())):
        raise ValueError("Need thirteen valid probabilities and an absolute error")
    best = min(counts.values())
    return tuple(i for i in RESIDUES if counts[i] <= best + 2*error)


def transfer_band(power, derivative, step):
    """State-independent two-arm prediction from a squared frequency."""
    if min(power, derivative, step) < 0:
        raise ValueError("Invalid bound")
    high = power*step**2/4
    return Band(max(0., high - derivative**2*step**4/48), min(1., high))


def second_moment(count, error, duration, derivative):
    if not (0 <= count <= 1 and 0 <= error < 1 and duration.low > 0 and derivative >= 0):
        raise ValueError("Invalid two-arm measurement")
    return Band(4 * max(0., count-error) / duration.high**2,
                4 * min(1., count+error) / duration.low**2 + derivative**2*duration.high**2/12)


def shift(active, erased):
    square = active - erased
    if square.high < 0:
        raise ValueError("Response decreased on activation")
    return Band(sqrt(max(0., square.low)), sqrt(square.high))


def forecast(meter, baseline, mass, step, error):
    """Worst-case interval over all legal states and count errors, before observing."""
    if baseline.kinetic_square != meter.kinetic_square:
        raise ValueError("Transport must be unchanged")
    # Include the displacement of the reported centre *and* the radius
    # the reader applies to it, for both clock and response.
    duration = elapsed(clock(step), 2*error)

    def range_of(measurement, m):
        d = measurement.second_derivative
        possible = transfer_band(m*m + measurement.kinetic_square, d, step)
        low = second_moment(possible.low, 2*error, duration, d).low
        high = second_moment(possible.high, 2*error, duration, d).high
        return Band(low, high)

    return shift(range_of(meter, mass), range_of(baseline, 0))
