"""Paired proper clock reader in an arbitrary common orthonormal frame.

The inputs are curvature coefficients from matched cones, plus relative
proper rates along four paths. This file supplies no such rates from v5.
"""

from math import log

import numpy as np

from .. import panel


def normals():
    return np.array([f.normal for f in panel.settings()], dtype=float)


def trace7(q):
    return 8 * sum(q[1:7]) / 9 - 28 * q[0] / 3


def reverse_rate(ratio, slopes, positive, negative):
    """Read phi from the ratio of durations. Slopes are derivatives of that
    ratio with respect to geometric mean duration on probes 0,1,3,5.
    Each cone coefficient is three times the mean squared-rate correction.
    Length and time inputs must use one external unit throughout.
    """
    if not ratio > 0:
        raise ValueError("Durations must be positive")
    plus = np.asarray(positive, dtype=float)
    minus = np.asarray(negative, dtype=float)
    if plus.shape != minus.shape or plus.shape not in {(10,), (11,)}:
        raise ValueError("Supply the first ten probes, optionally with the eleventh")
    n = normals()[: len(plus)]
    phi = -2 * log(ratio)
    grad = np.linalg.solve(n[[0, 1, 3, 5]], -2 * np.asarray(slopes) / ratio)
    norm = grad[1:] @ grad[1:] - grad[0] ** 2
    nu = n @ grad
    transverse = nu**2 + norm
    even = (plus * ratio + minus / ratio) / 2
    odd = (plus * ratio - minus / ratio) / 2
    # Invert with no prior for the potential or its derivative.
    measured = nu**2 + transverse / 8 - even
    wave = 2 * trace7(odd) / 3
    inverse, last = panel.decoder()
    prediction = np.mean(measured[:10])
    return {
        "phi": phi,
        "gradient": grad,
        "potential_by_probe": measured,
        "wave": wave,
        "einstein_residual": 3 - 9 * phi**2 + 8 * phi**4 - measured,
        "scalar_residual": wave + 18 * phi - 32 * phi**3,
        "held_odd": last @ (inverse @ odd[:10]),
        "held_potential": prediction,
        "mean_clock": even,
        "odd_clock": odd,
    }
