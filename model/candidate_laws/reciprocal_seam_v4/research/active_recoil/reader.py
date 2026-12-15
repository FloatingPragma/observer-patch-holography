"""Infer a finite dispersion from two motion records. Hold out the work and neutral gains."""

from math import log, sin, sqrt

import numpy as np

from ..native_pairs.frequency import TIMES, half_angle

TRIALS = 2**32
SEED = 1459
STEPS = 1024
TRAIN = (1., .5)
AUDIT = (.25, .125)
RESERVE = .6
STOPS = (1, 5, 37, 113, 1027, 65521)
MARGINS = 4096
ERROR = sqrt(log(2*MARGINS/.01)/(2*TRIALS))+1e-8
RADIUS = 48*ERROR+1e-6


def excess(k):
    """One uniformly sampled middle seat in each of two independent copies."""
    a, b = np.asarray(k)
    if a.shape != b.shape or np.min(k) < 0 or np.max(k) > TRIALS:
        raise ValueError("Invalid pair of detector records")
    return 24*(b-a)/TRIALS


def read(k, *, doubled=None):
    """Each angle is in (0,π/2). At doubled spacing test for the first half first."""
    y = excess(k)
    if doubled is None:
        return half_angle(-y, RADIUS)
    # y2/y1 = 4 cos² E. Rule out E ≥ π/4 before unwrapping 2E.
    if y[1] <= RADIUS or y[2]-2*y[1] <= 3*RADIUS:
        raise ValueError("Ambiguous doubled clock")
    lo, hi = half_angle(-excess(doubled), RADIUS)
    return lo/2, hi/2


def infer(full, half):
    """For E(s)² = m² + 2s²g² recover m and g without either clock or work price."""
    m, g = [], []
    for a, b in zip(full, half[::-1], strict=True):
        if not b < a < 2*b or b <= 0:
            raise ValueError("Unresolved positive intercept or slope")
        g.append(sqrt(2*(a*a-b*b)/3))
        m.append(sqrt((4*b*b-a*a)/3))
    return dict(price=m[::-1], gain=g)


def angle(fit, s):
    return [sqrt(m*m+2*(s*g)**2) for m, g in zip(fit["price"], fit["gain"], strict=True)]


def predict(fit):
    """For a third-turn impulse the opposed amplitude has squared modulus 3/4."""
    lo, hi = angle(fit, RESERVE)
    g, h = fit["gain"]
    a = 1.5*(RESERVE*g/hi)**2
    b = 1.5*(RESERVE*h/lo)**2
    predictions = []
    for t in STOPS:
        p = sin(t*(lo+hi)/2)**2
        e = t*(hi-lo)/2
        predictions.append([a*max(0., p-e), b*min(1., p+e)])
    return predictions
