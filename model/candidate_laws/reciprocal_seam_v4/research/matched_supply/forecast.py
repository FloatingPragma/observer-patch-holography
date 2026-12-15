"""Neutral and colour calibration only. Test every subset of five local tip supplies."""

from math import hypot, log, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ..open_guide.balance import calibrate

N = 3
FIELDS = (0, -1)
TICKS = (1, 7, 23, 71, 256)
TRIALS = 4_000_000
SEED = 1063
CLOCK_SEED = 1069
MASKS = tuple(range(32))
GROUPS = (0, 0b01010, 0b10101, 0b11111)


def local_matrix(f, mask, g, q):
    """Use the blank and one-offer input, with no ramp and no spectroscopic data."""
    d = (1+2*f/3)*q
    blocks = []
    for j in range(5):
        biased = 0 if mask >> j & 1 else d
        sign = (-1)**j
        blocks.append(np.array([[sign*g, -g], [-g, sign*(g+biased)]]))
    h = block_diag(*blocks)
    for i in range(8):
        j, r = divmod(i, 2)
        h[i, i+2] = h[i+2, i] = (-1)**(j+r)*g
    return h


def prices(f, mask, calibration):
    """The uniform A mode cancels at every B if all A contacts agree."""
    if mask & 0b10101 == 0b10101:
        return 0., 0.
    if mask & 0b10101:
        raise ValueError("Nonuniform A contacts")
    values = []
    for g, q in zip(calibration["gain"], calibration["colour"]["field"], strict=True):
        d = (1+2*f/3)*q
        values.append(g+d/2-hypot(g, d/2))
    return tuple(values)


def plan():
    seed = 1061
    cal = calibrate(32_000_000, np.random.default_rng(seed))
    g = cal["gain"]
    q = cal["colour"]["field"]
    width = (4*(g[1]-g[0])+q[1]-q[0])/2
    count = len(FIELDS)*len(MASKS)*len(TICKS)*2*10
    eps = sqrt(log(2*count/.01)/(2*TRIALS))
    rows = []
    for f in FIELDS:
        for mask in MASKS:
            h = local_matrix(f, mask, sum(g)/2, sum(q)/2)
            for t in TICKS:
                move = abs(expm(-1j*t*h))**2
                blank = move[:, [2, 3, 6, 7]].sum(axis=1)
                rows.append(dict(field=f, mask=mask, tick=t, blank=blank.tolist(),
                                 loaded=(blank+move[:, 0]).tolist(), limit=2*t*width+1e-8))
    clocks = [dict(field=f, mask=s, price=prices(f, s, cal)) for f in FIELDS for s in GROUPS]
    return dict(seed=seed, calibration=cal, count=count, error=eps, rows=rows, clocks=clocks)
