"""Separate a fixed-stock gap, a local work prediction and a mobile comparison."""

from math import asin, pi

import numpy as np

from .catalogue import calibration
from .formation_meter import SIGN, interior, signs
from .meter import bounds, iv

LAG = 512
REPEATS = 6


def price(pair):
    """Two sharp probabilities, with no flux or generator as reader input."""
    g, d = calibration(pair)
    w = iv.sqrt(g**2+d**2)
    if not (.785 < g.a and g.b < .786 and .785 < w.a and w.b < .787):
        raise ValueError("Outside the four-count isolation band")
    return g, d, d**2/(w+g)


def phase(x, y, error):
    if min(abs(x), abs(y)) <= error:
        raise ValueError("Missing contrast")
    a = np.angle(y/x)
    radius = asin(error/abs(x))+asin(error/abs(y))+1e-11
    return iv.mpf(a)+iv.mpf([-radius, radius])


def gap(bank):
    """No fitted centre. One count fixes the lift for the long comparison."""
    start, one, late = signs(bank, 3)
    if min(abs(start), abs(one), abs(late)) < .20 or np.ptp(np.abs([start, one, late])) > 2e-8:
        raise ValueError("Lost lowest line")
    error = SIGN+1e-12
    coarse = phase(start, one, error)
    fine = phase(start, late, error)/LAG
    if (max(abs(coarse).b, abs(fine).b) >= pi/LAG or
            coarse.b < fine.a or fine.b < coarse.a):
        raise ValueError("Inconsistent delay or clock branch")
    return fine


def read(pair, filtered, ports, opening, wait):
    g, _, h = price(pair)
    measured = gap(filtered)
    # The complementary charged word lies above the one-per-end line.
    residual = measured-2*h
    w = g+measured/2
    p = (g*iv.sin(w)/w)**2
    inertia = iv.sin(2*w)/p
    moving = interior(ports, wait)
    z0, z1 = signs([opening, wait], 2)
    if min(abs(z0), abs(z1)) < .99:
        raise ValueError("Missing clock reference")
    # Two equal arms per two-count sweep, plus one two-count electric wait.
    bridge = -phase(z0, z1, SIGN)/2
    mobile = -bridge-iv.mpf(moving["bottom"])
    return dict(local_gap=bounds(2*h), clock_gap=bounds(measured),
                extra_pair_price=bounds(residual), half_gap=bounds(measured/2),
                predicted_inertia=bounds(inertia), transferred_inertia=moving["inertia"],
                bridge=bounds(bridge), mobile_gap=bounds(mobile))
