"""Mask the exiting intensity and test its prediction from a coarse analyzer direction."""

import numpy as np
from numpy.linalg import norm
from .carrier import need
from .instruments import photon, E, R, T

# An analyzer exports three rounded cosines, never an intensity or a precision
# derived from the intensity. Each component is rounded to a thousandth.
DIFFERENCES = np.linalg.inv(T[:3] - T[3])
RAY_ERROR = 4 * np.sqrt(3) * R * norm(DIFFERENCES, 2)
BIN_ERROR = np.sqrt(3) * 0.0005


def mask(projections):
    """Differences of four projections eliminate the unpolarized part."""
    v = DIFFERENCES @ (2 * (projections[:3] - projections[3]))
    size = norm(v)
    if size == 0:
        return None
    return np.round(v / size, 3)


def predict(state, incoming, direction):
    """Predict outgoing power without the terminal or outgoing wave readings."""
    if direction is None:
        return None
    h, r = state
    pulse = photon(incoming)
    power = pulse[0]
    v = pulse[1:]
    total = h[1:] + v
    den = h[0] + power - total @ direction
    top = h[0] * power - h[1:] @ v
    scale = norm(total) + r + E
    constant = r * norm(pulse) + (norm(h) + r) * E + 2 * RAY_ERROR * scale
    slope = (1 + norm(direction)) * (r + E) + BIN_ERROR * scale
    if den <= slope:
        return None
    estimate = top / den
    return estimate, (constant + abs(estimate) * slope) / (den - slope)


def compare(state, pulse, counts):
    forecast = predict(state, pulse[:5], mask(pulse[6:10]))
    # Only open the power meter after the forecast is frozen.
    counts["reactions"] += 1
    if forecast is None:
        return
    g, r = forecast
    seen = pulse[5]
    need(abs(g - seen) <= r + R, "outgoing intensity")
    counts["bounded"] += 1
    if r <= 0.02:
        counts["narrow"] += 1
        counts["reject_equal"] += int(abs(g - pulse[0]) > r + R)
        counts["power_change"] += int(abs(seen - pulse[0]) > 0.1)
