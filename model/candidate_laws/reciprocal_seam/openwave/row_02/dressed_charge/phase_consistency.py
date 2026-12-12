"""Consistency of the angular errors on an observer's doubling schedule."""

import numpy as np


def doubled_errors(bounds, residual, radius, message):
    """Intersect the current error band with every prior measurement.

    If the true phase exceeds the last reading by e, its double exceeds
    this reading by 2e − residual. Keep errors relative to each reading
    so the calculation also works for delays beyond 2**53.
    """
    low, high = bounds
    low = np.maximum(-radius, 2*low - residual)
    high = np.minimum(radius, 2*high - residual)
    if not np.all(low <= high):
        raise ValueError(message)
    return low, high
