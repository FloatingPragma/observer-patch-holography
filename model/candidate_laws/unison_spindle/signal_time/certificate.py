"""An independent rational bound for the four disjoint windows on L2-520093."""
from fractions import Fraction as F

import numpy as np

KEY = 'L2-520093'
# Gain, first moment, and the gain variance, covariance and moment variance.
# Units of 10^-6, checked against both calculations below.
DATA = (
    (963032, -80729, 13833, 3142, 85535),
    (1345325, 195011, 25328, 10589, 153396),
    (995212, -1409374, 89733, 79070, 654757),
    (1681614, 465531, 188701, 174025, 1210264),
)
OFFSETS = (-140, -165, 150, -1035)  # hundredths


def check_bounds():
    """Each positive cubic gives a lower line for a squared standardized residual."""
    for row, sign, offset in zip(DATA, (-1, 1, 1, -1), OFFSETS, strict=True):
        x, y, a, b, c = [F(n, 10**6) for n in row]
        slope = 6*sign
        intercept = F(offset, 100)

        def evaluate(t):
            r = y-t*x
            v = c-2*t*b+t*t*a
            line = slope*t+intercept
            return r*r-line*v, -2*r*x-slope*v-line*(2*t*a-2*b)

        # The input envelope is 2*10^-6 per component. Over |t| <= 3,
        # the nominal residual has magnitude <= 8 and the line <= 29.
        if abs(y)+3*abs(x) > 8 or abs(intercept)+18 > 29:
            raise ValueError('invalid perturbation bounds')
        if a <= 0 or a*c <= b*b+F(32, 10**6)*a:
            raise ValueError('unresolved variance')
        step = F(1, 20)
        for i in range(-60, 60):
            left, dl = evaluate(i*step)
            right, dr = evaluate((i+1)*step)
            if min(left, left+step*dl/3, right-step*dr/3, right) <= F(12, 10000):
                raise ValueError('uncertified response bound')
    return F(sum(OFFSETS), 100)


def verify(span, groups, limit):
    """Check that the measured inputs lie in the envelopes used by the proof."""
    if span < 45 or limit >= 27.89:
        raise ValueError('different event or risk calibration')
    rows = []
    cost = 0.
    for values, cov, _, _, _, _, cross in groups:
        if np.any(cross):
            raise ValueError('reused answers')
        for (x, y), v in zip(values, cov, strict=True):
            rows.append([x, y, v[0, 0], v[0, 1], v[1, 1]])
            cost += y*y/v[1, 1]
    error = float(abs(np.array(rows)-np.array(DATA)/1.e6).max())
    if not error < 2.e-6:
        raise ValueError('incompatible moment readings')
    intercept = check_bounds()
    return dict(max_error=error, zero_cost=float(cost),
                max_drop=float((F(2789, 100)-intercept)/6))
