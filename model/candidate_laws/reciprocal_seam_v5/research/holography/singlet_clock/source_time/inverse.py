"""Separate charge response, field timing and the rate of the paired clock."""

from dataclasses import dataclass

import numpy as np

from ..dimer.exchange.echo import read

FRACTIONS = 8192
TAPES = 12


@dataclass(frozen=True)
class Estimate:
    centre: np.ndarray
    radius: float
    smallest: float
    misses: int
    inconsistent: bool


def source(poles, scan, n, *, resolution=None):
    """Use only the unshifted, unreflected settings to estimate all three means.

    Test the reflected answers and the residuals against that fit. Unknown
    preparation and clock labels do not enter either step.
    """
    eps = np.sqrt(np.log(2*FRACTIONS/.0025)/(2*(resolution or n)))+1e-10
    p = np.asarray(poles, float)/n
    y = np.asarray(scan, float)/n
    # Mean over all opposite-pole pairs. Each column is one half-difference.
    offset = p.mean(axis=(0, 1))
    response = ((p[:, 0]-p[:, 1])/2).transpose(1, 2, 0)
    # A true Bloch vector has l1 norm at most sqrt(3).
    budget = eps*(2+np.sqrt(3))
    u, _, rank, singular = np.linalg.lstsq(response[0], y[0]-offset[0], rcond=None)
    if rank != 3 or singular[-1] <= np.sqrt(33)*eps:
        raise ValueError("The calibration does not establish three independent responses")
    radius = np.sqrt(11)*budget/singular[-1]
    residual = abs(y-offset-response @ u)
    limit = budget+np.linalg.norm(response, axis=2)*radius
    wrong = np.linalg.norm(u) > 1+radius or np.any(residual[0] > limit[0])
    return Estimate(u, float(radius), float(singular[-1]),
                    int(np.count_nonzero(residual[1] > limit[1])), bool(wrong))


def elapsed(banks, links, n, *, resolution=None):
    """Leave every interval tied when the fringe is lost."""
    observed = [read.fringe(row, trials=n) for row in banks]
    if resolution is not None:
        observed = [read.Fringe(a.z, a.error*np.sqrt(n/resolution)) for a in observed]
    return read.infer(*observed, links)


def paired_rate(ticks, pairs):
    """Invert two tail bounds for a renewal starting at zero, without the polar bias."""
    if not (0 <= ticks <= pairs and pairs > 0):
        raise ValueError("Inconsistent tick count")
    tail = .0025/(2*TAPES)

    def edge(z, k):
        log_f = (np.log(tail)+pairs*np.log(z))/k
        square = ((1-z)**2/np.expm1(log_f)**2-(1-z))/z
        return float(np.sqrt(max(0., square)))

    lo = edge(.997, ticks) if ticks else 0.
    hi = edge(1.003, ticks+1) if pairs*np.log(1.003) > -np.log(tail) else 1.
    return lo, min(1., hi)
