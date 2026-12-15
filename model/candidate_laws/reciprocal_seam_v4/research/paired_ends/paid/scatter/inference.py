"""Weigh by work received from the mark, without a charged spectrum or a supplied speed."""

from math import comb, log, sqrt

import numpy as np

from .. import detector, read
from . import collision as c

# Union over binary questions, including all absolute-pitch thresholds.
BUDGET = 2**20
PAD = 1e-10
ERROR = sqrt(log(2*BUDGET/.01)/(2*detector.TRIALS))+PAD
# Low rest term displacement for |k|T <= 2 at n >= 8.
BAND = 2.4e-8
H = len(c.HARMONICS)
FOURIER = np.array([sum((-1)**j*comb(2*k, k)*comb(2*k+1, k-j)/(16**k*(2*k+1))
                        for k in range(j, H)) for j in range(H)])


def binary(counts, shape):
    a = np.asarray(counts)
    if a.shape != shape or a.dtype.kind not in "iu" or np.any((a < 0) | (a > detector.TRIALS)):
        raise ValueError("Malformed receiver counts")
    return a/detector.TRIALS


def loss(counts):
    p = binary(counts, (2, H))
    mean = (2*p-1) @ FOURIER
    width = 4*ERROR*abs(FOURIER).sum()+2e-10
    return mean[0]-mean[1], width


def margins(data, n, pitch):
    """Two independent measurements of the same momentum distribution."""
    p, q = c.aperture(pitch)
    rows = []
    for key in ("charge", "colour"):
        raw = np.asarray(data[key])
        table = binary(raw, (2, len(p)))
        if np.any(raw.sum(axis=1) != detector.TRIALS):
            raise ValueError("Missing or repeated recoil events")
        rows.append(table)
    charged, colour = rows
    if np.max(abs(np.cumsum(charged-colour, axis=1))) > 2*ERROR:
        raise read.Unresolved("The two momentum records disagree")
    v = np.sin(c.pitches(n, p))*2**n
    back = np.sum(colour[:, q < 0], axis=1)
    return v, charged, back


def switch(data, gain):
    """Net work supplied by engaging, then removing, the contact."""
    p = binary(data["tap"], (2,))
    g, dg = gain
    if not 0 <= dg <= g <= 1:
        raise ValueError("Invalid contact calibration")
    value = g*(p[0]-p[1])
    width = 2*ERROR*(g+dg)+dg*abs(p[0]-p[1])
    return value, width


def measured(data, n, pitch, gain, *, from_colour=False):
    v, weights, back = margins(data, n, pitch)
    if from_colour:
        weights = binary(data["colour"], weights.shape)
    a, da = loss(data["clock"])
    g, dg = switch(data, gain)
    return dict(v=v, weights=weights, gain=a+g, error=da+dg+2*BAND,
                loss=a, contact=g, reverse=back)


def factors(row, edges):
    """Bound the increase in kinetic energy per unit of the unknown scale."""
    v = row["v"]
    z = edges[:, None]
    square = v**2
    nonzero = square > 0
    roots = np.sqrt(z+(1-z)*square)
    small = np.minimum(roots[:-1], roots[1:])+np.sqrt(z[:-1])
    large = np.maximum(roots[:-1], roots[1:])+np.sqrt(z[1:])
    lower = np.divide(square, large, out=np.zeros_like(large), where=nonzero)
    upper = np.divide(square, small, out=np.zeros_like(small), where=nonzero)
    # The kernel is increasing in |v|, with range bounded by the largest upper value.
    delta = row["weights"][1]-row["weights"][0]
    allowance = 2*ERROR*upper.max(axis=1)
    positive, negative = np.maximum(delta, 0), np.minimum(delta, 0)
    return (lower @ positive+upper @ negative-allowance,
            upper @ positive+lower @ negative+allowance)


def fit(rows):
    """Allow all positive speeds and rest prices, including both limiting shapes."""
    lo, hi = 0., 1.
    for _ in range(6):
        grid = np.linspace(lo, hi, 129)
        bottom, top = np.zeros(128), np.full(128, np.inf)
        for row in rows:
            a, b = factors(row, grid)
            if np.min(a) <= 0 or row["gain"] <= row["error"]:
                raise read.Unresolved("Recoil has no resolved positive increment")
            bottom = np.maximum(bottom, (row["gain"]-row["error"])/b)
            top = np.minimum(top, (row["gain"]+row["error"])/a)
        keep = bottom <= top
        if not keep.any():
            raise read.Unresolved("Incompatible recoil settings")
        lo, hi = grid[:-1][keep].min(), grid[1:][keep].max()
    if lo <= 0 or hi >= 1:
        raise read.Unresolved("A limiting dispersion survives")
    z = np.array([lo, hi])
    scale = np.array([bottom[keep].min(), top[keep].max()])
    speed = scale/np.sqrt(1-z)
    return dict(price=scale*np.sqrt(z)/(1-z), speed=speed, shape=z, scale=scale)


def transfer(row, gain, estimate):
    """Predict the neutral loss from the withheld pitch's charge record and switch."""
    a, b = factors(row, estimate["shape"])
    if a[0] <= 0:
        raise read.Unresolved("Unresolved held increment")
    cost = estimate["scale"]*[a[0], b[0]]
    value, width = gain
    return cost-value+np.array([-1, 1])*(width+2*BAND)
