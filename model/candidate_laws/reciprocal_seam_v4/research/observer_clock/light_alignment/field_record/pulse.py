"""Distinguish the two field settings after the same offer on the same input."""

from fractions import Fraction as F
from math import exp

import numpy as np

from ..causal_range import signal
from ..joint_price import bath
from ..return_field import comparison, reference


LOW = F(1715, 10000)
HIGH = F(17371, 100000)
CREDIT = F(2135, 10000)
FIELD = F(19194, 100000)
COUNTS = 38


def forecast():
    """A uniform score on the entire bought band, including mixed prices."""
    a, b = F(314159, 100000), F(314160, 100000)
    radius = F(632, 1000)
    # Live field near a maximum, cancelled floor near a minimum.
    if not ((11*b/2-radius)**2 <= COUNTS**2*FIELD <= COUNTS**2*CREDIT
            <= (11*a/2+radius)**2 and (5*b)**2 <= COUNTS**2*LOW <= (5*a+F(3, 100))**2):
        raise ValueError("Check the two phases")
    live = (1-radius**2/2)**2
    # Verify an upper bound on the derivative using the squared inequality.
    cap = 46
    if 4*LOW*cap**2 <= COUNTS**2:
        raise ValueError("Check the transfer slope")
    cancelled = F(3, 100)**2+cap*(HIGH-LOW)
    threshold = F(37, 100)
    width = min(live-threshold, threshold-cancelled)
    if width <= 0:
        raise ValueError("No separation")
    return dict(counts=COUNTS, full_min=float(live), control_max=float(cancelled),
                control_purchase=float((CREDIT-HIGH)/(CREDIT-LOW)), threshold=float(threshold),
                risk=12*exp(-2*64*float(width)**2))


def comparison_test(data, alpha, env, trial, floor):
    """Reuse the full-field source after cancelling each transverse write."""
    n = len(trial)//2
    block = bath.G*signal.projected(data, n, np.ones(len(alpha)))
    angle = comparison.ANGLE
    error = comparison.square(block+comparison.diagonal(floor), float(LOW)+angle,
                              margin=.00002)
    weights = (abs(trial.reshape(n, 2))**2).sum(axis=1)
    hopping = float(np.vdot(trial, block @ trial).real)
    bills = {key: float(hopping+angle+weights @ ((hi+comparison.PAD)/reference.TICKS))
             for key, (_, hi) in env.items()}
    if max(bills.values()) >= float(HIGH):
        raise ValueError("Check the mean control price")
    return dict(**forecast(), upper=bills, residual=error)
