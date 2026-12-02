"""Experiments on the coupled v2 original-partner spin records."""

import numpy as np


NATIVE_TICKS = 1 << 53


def native_equal_ticks(correlations):
    """Number of 53-bit native draws that satisfy outcome()'s strict equality-event threshold."""
    p = np.clip((1 + np.asarray(correlations, dtype=np.float64)) / 2, 0, 1)
    return np.ceil(p * NATIVE_TICKS).astype(np.int64)
