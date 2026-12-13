"""Read the line positions from central sign probabilities alone."""

from math import asin, pi

import numpy as np
from scipy.linalg import eig

from .meter import bounds, iv

ERROR = 1e-9
SIGN = 3e-9
LINE = 4e-6
# Eight shifts selected for conditioning on simulated single-arm data.
SHIFTS = np.array([0, 5, 6, 9, 10, 14, 16, 17])
LAST = int(SHIFTS[-1]+1)
WIDTH, REPEATS, LAG = 64, 16, 32


def signs(bank, n):
    rates = np.asarray(bank, float)
    if (rates.shape != (n, 4) or not np.isfinite(rates).all() or rates.min() < 0
            or rates.max() > 1):
        raise ValueError("Invalid central charge rates")
    a, b, c, d = rates.T
    if max(abs(a+b-c-d)) > 4*ERROR:
        raise ValueError("Inconsistent terminal pulse")
    return (a-b)+1j*(c-d)


def pencil(m):
    """G and H are the Gram matrix and its one-sweep shift."""
    diff = SHIFTS[None, :]-SHIFTS[:, None]

    def moments(d):
        x = m[abs(d)]
        return np.where(d < 0, x.conjugate(), x)

    return moments(diff), moments(diff+1)


def spectrum(record, idle):
    z = signs(record, LAST+1)
    if np.max(abs(z)-abs(idle)) > 2*SIGN or abs(z[0]-idle[0]) > 2*SIGN:
        raise ValueError("Inconsistent opening")
    g, h = pencil(z/idle)
    if np.linalg.eigvalsh(g)[0] < .07:
        raise ValueError("Unresolved span")
    values, vectors = eig(h, g)
    angles = -np.angle(values)
    rays = np.exp(-1j*angles)
    if np.max(np.linalg.norm(h @ vectors-(g @ vectors)*rays, axis=0)) > 1e-7:
        raise ValueError("Inconsistent shift")
    lines = np.sort(angles)
    if lines[0] < -.17 or lines[-1] > 3.1 or np.min(np.diff(lines)) < .14:
        raise ValueError("Unresolved clock branch")
    return [round(float(t), 9) for t in lines]


def predict(stopped, left, right):
    idle = signs(stopped, LAST+1)
    if np.min(abs(idle)) < .99:
        raise ValueError("Unresolved blank")
    cost = -np.angle(idle[1]/idle[0])
    if abs(cost) > .2 or max(abs(idle-idle[0]*np.exp(-1j*cost*np.arange(LAST+1)))) > 2e-7:
        raise ValueError("Inconsistent wait")
    a, b = [spectrum(r, idle) for r in (left, right)]
    offsets = np.add.outer(a, b)-a[0]-b[0]
    separation = abs(np.angle(np.exp(1j*offsets))).ravel()[1:].min()
    if separation < .14:
        raise ValueError("Unresolved pair")
    return dict(wait=round(float(cost), 9), left=a, right=b,
                target=round(float(cost)+a[0]+b[0], 8))


def interior(ports, wait):
    """Infer the mobile lower edge and its inverse curvature from four transfers."""
    # Each returned complex amplitude is a ratio to the one-sweep idle reading.
    denominator = signs([wait], 1)[0]
    if abs(denominator) < .99:
        raise ValueError("Unresolved interior reference")
    a, b, x, y = signs(ports, 4)/denominator
    e = 6.1e-9
    if abs(x-y) > 2*e:
        raise ValueError("Disagreeing directed hops")
    same, hop = (a+b)/2, (x+y)/2

    def box(t):
        return iv.mpf(t) + iv.mpf([-e, e])

    c, s = box(-hop.real), box(-hop.imag)
    p = iv.sqrt(c**2+s**2)
    if p.a <= 0 or s.b >= 0:
        raise ValueError("Unresolved crossing phase")
    theta = iv.atan2(-s, c)
    z = (box(same.real)*c+box(same.imag)*s)/p-p
    if abs(z).b >= 1:
        raise ValueError("Closed branch gap")
    sine = iv.sqrt(1-z**2)
    return dict(crossing=bounds(p), centre=bounds(theta),
                bottom=bounds(theta-iv.atan2(sine, z)), inertia=bounds(sine/p))


def resolve(joint, start, prediction):
    x, y = signs(joint, 2)
    ref = signs([start], 1)[0]
    # At most 5e-11 coherent leakage from all off-target returns.
    error = SIGN+5e-11
    if (abs(ref) < .99 or min(abs(x), abs(y)) < .006 or abs(abs(x)-abs(y)) > 2*error
            or abs(x) > abs(ref)+error+SIGN):
        raise ValueError("Unresolved joint return")
    correction = -np.angle(y/x)/LAG
    radius = (asin(error/abs(x))+asin(error/abs(y)))/LAG+1e-10
    if abs(correction) > 2*LINE+2e-8+radius:
        raise ValueError("The live pair misses the predicted price")
    centre = float(prediction["target"]+correction)
    # The normalized delay kernel has modulus at least .99999 on the target.
    low = (abs(x)-error)/(abs(ref)+SIGN)
    high = (abs(x)+error)/((abs(ref)-SIGN)*.99999)
    return dict(angle=[centre-radius, centre+radius],
                launch_weight_on_transfer=[float(low), float(high)])
