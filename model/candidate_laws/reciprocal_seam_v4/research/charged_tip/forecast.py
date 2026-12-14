"""Predict the response of two ordinary home holders from independent single-link meters."""

from math import asin, cos, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import meter

# In the one-transfer sector the indices are home-home, home-tip, tip-home, tip-tip.
BOOKINGS = ((0, 8), (0, 64), (-3, 64))


def parameter_ranges(reading):
    """Use the measured occupation as the mixing weight and the idle phase as the low line."""
    row = reading["rows"][0]
    hits = row["counts"][2]
    tail = reading["risk"]/(2*reading["rates"])
    r = meter.interval(hits, reading["trials"], tail)
    return dict(g=reading["calibration"]["g"], d=reading["calibration"]["d"],
                m=row["clock"], angle=(asin(sqrt(r[0]))-1e-8, asin(sqrt(r[1]))+1e-8))


def first_link(g, d, f):
    """Only the middle link visits. Both outer fields continue to accrue phase."""
    prices = np.array([0, 0, 1, 1, 2, 2], float)
    n = np.array([0, 1, 1, 1, 1, 2])
    field = d*(prices+n*n+2*f*n/3)
    swap = np.eye(6)[[1, 0, 2, 3, 5, 4]]
    return expm(-1j*(np.diag(field)+g*(np.eye(6)-swap)))


def probabilities(g, d, m, angle, f, t, shift=0.):
    """The stationary low and high columns both propagate through the hold."""
    u = np.array([[cos(angle), -sin(angle)], [sin(angle), cos(angle)]])
    phases = np.exp(-1j*t*np.array([m, 2*g+d-m]))
    leg = (u*phases) @ u.T
    edge = first_link(g, d, f)
    x = edge[:, 0].copy()
    x[1:5] = np.exp(-1j*t*(d*(1+2*f/3)+2*shift))*np.kron(leg, leg) @ x[1:5]
    return (abs(edge @ x)**2).tolist()


def predict(reading):
    intervals = parameter_ranges(reading)
    inputs = {k: (b+a)/2 for k, (a, b) in intervals.items()}
    e = {k: (b-a)/2 for k, (a, b) in intervals.items()}
    out = []
    for f, t in BOOKINGS:
        p = probabilities(**inputs, f=f, t=t)
        zero = probabilities(**inputs, f=f, t=t, shift=-inputs["m"])
        # One transition at each end and two simultaneous held links.
        link = 2*e["g"]+6*e["d"]
        side = 2*e["angle"]+t*(2*e["g"]+e["d"]+e["m"])
        error = 2*link+2*side+t*e["d"]+1e-7
        out.append(dict(field=f, count=t, nominal=p, zero_shift=zero,
                        intervals=[(max(0., x-error), min(1., x+error)) for x in p]))
    return dict(input=intervals, wires=out)
