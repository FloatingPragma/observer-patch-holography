"""Infer the exchange convention from the public preparation and the first nine counts."""

from dataclasses import dataclass
from math import log, sqrt

import numpy as np

from . import amplitude

BUDGET = 1024


def allowance(n):
    return sqrt(log(2 * BUDGET / 0.001) / (2 * n)) + 6e-11


@dataclass(frozen=True)
class Fit:
    model: str
    minimum_odd: float
    maximum_odd: float
    low: np.ndarray
    high: np.ndarray


def fit(charges, fields, early, n):
    """Keep the entire compatible interval for the weight of the odd colour sector."""
    if len(early) != 9 or any(k < 0 or k > n for k in early):
        raise ValueError("Supply the readiness count and eight return counts")
    obs = np.asarray(early) / n
    eps = allowance(n)
    matches = []
    for model in amplitude.MODELS:
        def curve(odd):
            return np.array(amplitude.predictions(tuple(charges), tuple(fields), odd, model))

        even = curve(False)
        other = charges.count(1) == 2
        difference = curve(True) - even if other else np.zeros_like(even)
        lo, hi = 0.0, float(other)
        for error, slope in zip(obs - even[:9], difference[:9], strict=True):
            if abs(slope) < 1e-14:
                if abs(error) > eps + 1e-14:
                    hi = -1.0
                continue
            bounds = ((error - eps) / slope, (error + eps) / slope)
            lo = max(lo, min(bounds))
            hi = min(hi, max(bounds))
        if lo > hi:
            continue
        forecasts = [(even[9:] + w * difference[9:]).reshape(-1, 4) for w in (lo, hi)]
        matches.append(Fit(model, lo, hi, np.minimum(*forecasts), np.maximum(*forecasts)))
    return matches


def outside(forecast, late, n):
    """A positive component identifies a missed held count after its sampling allowance."""
    obs = np.array(late).reshape(len(amplitude.LATER), 4) / n
    return np.maximum(forecast.low - obs, obs - forecast.high) - allowance(n)
