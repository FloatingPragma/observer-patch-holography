"""A separate neutral pair calibrates a weak bridge. Freeze the dispersion test."""

from math import cos, log, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..charged_tip import meter
from ..native_pairs.clocks import WAITS
from . import forecast

HOLDS = 509
MASKS = (0, 0b010, 0b101, 0b111)
TIMES = (1024, 4096, 32768, 262144, 2097152)
TRIALS = 8_000_000
SEED = 1087
ERROR = sqrt(log(2*len(WAITS)*2*len(MASKS)*2*4/.01)/(2*TRIALS))+1e-7


def phase():
    """The extra colour hold compares one unit of squared field against zero."""
    return np.exp(1j*HOLDS/PHASE_DENOMINATOR)


def weak_rate(calibration, seed=1071):
    """Use a separate neutral exchange with the same two opposite comparison phases."""
    u = phase()
    swap = np.array([[0., u], [u.conjugate(), 0.]])
    h = RATE*(np.eye(2)-(swap+swap.conjugate())/2)
    p = [abs(expm(-1j*t*h)[1, 0])**2 for t in TIMES]
    k = np.random.default_rng(seed).binomial(TRIALS, p)
    angles = np.array(calibration["colour"]["field"])*HOLDS/9
    if not 1.5*np.pi < angles[0] < angles[1] < 2*np.pi:
        raise ValueError("Unresolved neutral branch")
    low = [g*cos(a) for g, a in zip(calibration["gain"], angles, strict=True)]
    for t, hits in zip(TIMES, k, strict=True):
        prob = meter.interval(hits, TRIALS, .01/(2*len(TIMES)))
        low = meter.refine(low, 2*t, [1-2*v for v in prob])
    return dict(times=TIMES, seed=seed, hits=k.tolist(), rate=low,
                impulse=[sqrt(2)*x for x in low])


def forecast_lines(calibration):
    dial = weak_rate(calibration)
    gain = calibration["gain"]
    q = calibration["colour"]["field"]
    a, b = dial["impulse"]
    if not 0 < a < b < .0007:
        raise ValueError("Outside weak comparison domain")
    rows = []
    for f in forecast.FIELDS:
        for mask in MASKS:
            g = sum(gain)/2
            d = (1+2*f/3)*sum(q)/2
            m = g*np.array([[1., -1.], [-1., 1.]])
            tip = np.diag([0., d])
            x = m if mask & 1 else m+tip
            y = m if mask & 2 else m+tip
            link = np.eye(2)*(a+b)/2
            off = np.linalg.eigvalsh(x)[0]
            levels = np.linalg.eigvalsh(np.block([[x, link], [link, -y]]))
            width = (gain[1]-gain[0])+(q[1]-q[0])/2+(b-a)/2
            rows.append(dict(field=f, mask=mask, rest=float(off),
                             moving=float(levels[2]), width=width))
    return dict(dial=dial, rows=rows)


def invert(static, moving, impulse):
    """Test E² = m² + k² together with the independent rest reading."""
    low, high = moving[0]-static[1], moving[1]-static[0]
    a, b = impulse
    if low <= 0:
        raise ValueError("No resolved kinetic increment")
    return ((a*a-high*high)/(2*high), (b*b-low*low)/(2*low))
