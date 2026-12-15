"""Predict the receiving tip from the neutral and colour calibrations alone."""

from math import hypot, sin

import numpy as np

from . import frequency

WAITS = (0, 1, 2, 4)
SEED = 941
TRIALS = 4_000_000


def forecast(clock, f, h):
    """Transport a filtered lower to a fresh cable without filtering again."""
    if f not in frequency.FIELDS or h not in frequency.FIELDS:
        raise ValueError("Uncertified bias")
    gain, scale = clock["gain"], clock["colour"]["field"]
    g, z = np.mean(gain), np.mean(scale)
    dg, dz = np.ptp(gain)/2, np.ptp(scale)/2
    d, e = (1+2*f/3)*z, (1+2*h/3)*z
    a, b = hypot(g, d/2), hypot(g, e/2)
    if gain[0] < .78 or gain[1] > .79 or scale[0] < .083 or scale[1] > .084:
        raise ValueError("Check the launch suppression on this range")
    first = .5-d/(4*a)
    last = .5-e/(4*b)
    rows = []
    for t in WAITS:
        rate = first+g*g*(d-e)*sin(b*t)**2/(2*a*b*b)
        # Discard the scalar part before bounding the release error.
        error = (dg+dz/2)*(1/.78+2*t)+1e-8
        rows.append(dict(wait=t, tip=float(rate), error=float(error)))
    return dict(source=f, destination=h, frozen=float(first), reset=float(last), rows=rows)
