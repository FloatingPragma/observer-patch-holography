"""Use signed count correlations, with no simulator times, pulse settings or law."""

from dataclasses import dataclass
from math import acos, asin, sqrt

import numpy as np

from ..reader import Band, envelope


def _check(table, error):
    if not (table.shape == (3, 3) and np.all(abs(table) <= 1 + 1e-12) and 0 <= error <= 1):
        raise ValueError("Expected nine signed means with an absolute error bound")
    singular = np.linalg.svd(table, compute_uv=False)
    # A matrix with nine entries bounded by e has operator norm at most 3e.
    if singular[-1] <= 3 * error + 1e-13:
        raise ValueError("Unresolved comparison or dependent detector settings")
    return singular


def _quotient(left, right, smallest, delta):
    result = np.linalg.solve(right.T, left.T).T
    bound = delta * (1 + np.linalg.norm(result, 2)) / (smallest - delta)
    return result, bound


@dataclass(frozen=True)
class Relay:
    table: np.ndarray
    pivot: tuple[int, int]
    uncertainty: float

    def predict(self, anchor, error=0.0):
        """One new scalar sets the strength. The other eight entries are withheld."""
        if not (0 <= error <= 1 and error < abs(anchor) <= 1 + 1e-12):
            raise ValueError("Unresolved anchor")
        v = self.table[self.pivot]
        if abs(v) <= self.uncertainty:
            raise ValueError("Unresolved relay")
        scale = anchor / v
        spread = (error + abs(scale) * self.uncertainty) / (abs(v) - self.uncertainty)
        bound = abs(scale) * self.uncertainty + spread * (abs(v) + self.uncertainty)
        return self.table * scale, float(bound)


def relay(first, local, second, error=0.0):
    """Match the two detector banks at the intermediate home via its local record."""
    _check(first, error)
    _check(second, error)
    s = _check(local, error)
    delta = 3 * error
    transform, defect = _quotient(second, local, s[-1], delta)
    table = transform @ first
    bound = defect * (np.linalg.norm(first, 2) + delta) + delta * np.linalg.norm(transform, 2)
    row, col = np.unravel_index(abs(table).argmax(), table.shape)
    return Relay(table, (int(row), int(col)), float(bound))


def _cosine(early, later, s, t, error):
    delta = 3 * error
    q, defect = _quotient(later, early, s[-1], delta)
    sign = np.linalg.slogdet(q)[0]
    # The scalar factor may reverse sign. Bounds on each singular value
    # bound the magnitude of the real cube root of the determinant ratio.
    factors = [
        sign * np.cbrt(np.prod((s + shift) / (t - shift))) for shift in (-delta, delta)
    ]
    trace = float(np.trace(q))
    values = [(f * v - 1) / 2 for f in factors for v in (trace - 3 * defect, trace + 3 * defect)]
    return envelope(values)


def angle(early, later, error=0.0):
    """Principal angle between comparisons made with the same two fixed banks."""
    s, t = _check(early, error), _check(later, error)
    forward = _cosine(early, later, s, t, error)
    backward = _cosine(later, early, t, s, error)
    lo = max(-1, forward.low, backward.low)
    hi = min(1, forward.high, backward.high)
    if lo > hi + 1e-9:
        raise ValueError("Incompatible clock traces")
    return Band(acos(np.clip(hi + 1e-9, -1, 1)), acos(np.clip(lo - 1e-9, -1, 1)))


def angle_ratio(primary, secondary):
    """Ratio of two advances, each assumed to lie on its first half turn."""
    if primary.low <= 0 or secondary.low <= 0:
        raise ValueError("Need two resolved advances")
    return Band(secondary.low / primary.high, secondary.high / primary.low)


@dataclass(frozen=True)
class Visibility:
    signal: Band
    coherence: Band


def detector_metric(zero, received, error):
    """Whiten the two identical banks from equally spaced local readings."""
    if zero.shape != (3, 3) or not np.all(abs(zero) <= 1 + 1e-10):
        raise ValueError("Invalid local calibration")
    if received.shape != (3, 3) or not np.all(abs(received) <= 1 + 1e-10) or not 0 <= error <= 1:
        raise ValueError("Invalid signed comparisons")
    indices = np.arange(3)
    gram = zero[abs(indices[:, None] - indices), 0]
    eigen, axes = np.linalg.eigh(gram)
    if eigen[0] <= 3 * error + 1e-12:
        raise ValueError("Detector axes unresolved")
    whiten = (axes / np.sqrt(eigen)) @ axes.T
    delta = (3 * error + 1e-12) / eigen[0]
    return whiten, delta


def visibility(zero, received, error=0.0):
    """Ordered process with equal settings and a common rotation axis.

    The first column at zero separation supplies the Gram matrix. All singular
    values of the undistorted transfer are recovered without the pulse rate.
    """
    whiten, delta = detector_metric(zero, received, error)
    s = np.linalg.svd(whiten @ received @ whiten, compute_uv=False)
    lower = np.maximum(0, (s - delta) / (1 + delta))
    upper = np.minimum(1, (s + delta) / (1 - delta))
    if np.any(lower > upper) or lower[1] > upper[2]:
        raise ValueError("Incompatible with a single rotation axis")
    if lower[0] <= 0:
        raise ValueError("No resolved arrival")
    return Visibility(
        Band(float(lower[0]), float(upper[0])),
        Band(float(lower[1] / upper[0]), min(1.0, float(upper[2] / lower[0]))),
    )


def fork_angle(arrival, links):
    """Principal angular separation on the specified two-arm contact order.

    The five transfer probabilities come from fresh single-contact bookings.
    No pulse lengths or detector axes enter.
    """
    a, b, c, d, e = links
    short = Band(a.low * c.low * (1 - e.high), a.high * c.high * (1 - e.low))
    long = Band((1 - a.high) * b.low * d.low * e.low, (1 - a.low) * b.high * d.high * e.high)
    if min(short.low, long.low) <= 0:
        raise ValueError("Both routes must be resolved")
    total = arrival.signal
    scale = short + long
    if total.low > scale.high or scale.low > total.high:
        raise ValueError("Incompatible route weights")
    lo, hi = arrival.coherence
    lower = max(scale.low, total.low) ** 2 * (1 - hi**2) / (4 * short.high * long.high)
    upper = min(scale.high, total.high) ** 2 * (1 - lo**2) / (4 * short.low * long.low)
    if lower > 1:
        raise ValueError("Visibility below two-route minimum")
    return Band(2 * asin(sqrt(lower)), 2 * asin(sqrt(min(1, upper))))
