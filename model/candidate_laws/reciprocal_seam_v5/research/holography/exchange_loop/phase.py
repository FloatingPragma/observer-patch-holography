"""Infer a continuous phase from negative questions through count eight only."""

from dataclasses import dataclass
from functools import lru_cache
from math import log, sqrt

import numpy as np

from . import fork

BUDGET = 2**16


def allowance(n):
    return sqrt(log(2 * BUDGET / 0.001) / (2 * n)) + 6e-11


@lru_cache(maxsize=1)
def standards():
    rows = tuple(fork.calibrate(w) for w in fork.representatives())
    return rows, np.stack([row.early for row in rows])


def match(visible, eps, withheld):
    """The input has five columns, in station order with the named column absent."""
    if withheld not in range(6) or np.shape(visible) != (7, 5):
        raise ValueError("Withhold one of six stations at every early count")
    rows, library = standards()
    error = np.abs(np.delete(library, withheld, axis=2) - visible)
    found, = np.flatnonzero(error.max(axis=(1, 2)) <= eps)
    return found, rows[found]


@dataclass(frozen=True)
class Prediction:
    index: int
    phase: complex
    radius: float
    early: np.ndarray
    late: np.ndarray
    error: np.ndarray
    crossing: np.ndarray
    crossing_error: np.ndarray


def fit(early, pairs, n, withheld):
    """Treat the phase as a point of the unit circle, with no supplied list of choices."""
    if (np.shape(pairs) != (8,) or np.shape(early) != (7, 5) or n <= 0
            or not all(0 <= k <= n for k in np.r_[np.ravel(early), pairs])):
        raise ValueError("Supply the early frequencies and the eight terminal counts only")
    eps = allowance(n)
    index, c = match(np.asarray(early) / n, eps, withheld)
    observed = np.asarray(pairs) / n
    d = observed[:4] - observed[4:]
    r = c.response
    # Each difference is within 2 eps. Convert the Euclidean error through
    # the least-squares inverse, then allow for projection to the circle.
    point = complex(*np.linalg.lstsq(r, d, rcond=None)[0])
    bound = 4 * eps / np.linalg.svd(r, compute_uv=False)[-1] + 1e-10
    if bound >= 1 or abs(abs(point) - 1) > bound:
        raise ValueError("The phase is unresolved or inconsistent with a unitary crossing")
    phase = point / abs(point)
    radius = bound + abs(abs(point) - 1)
    rates, later = c.predict(phase)
    if np.any(abs(rates - observed) > eps + radius * abs(c.pair[:, 1])):
        raise ValueError("Incompatible mark frequencies")
    error = eps + radius * (np.abs(c.late) @ np.arange(c.late.shape[1]))
    return Prediction(index, phase, radius, c.early[:, withheld], later, error,
                      (c.crossing @ [1, phase]).real, eps + radius * abs(c.crossing[:, 1]))
