"""Predict a coupled release from parked battery records and independent guide calibrations."""

from math import hypot, sqrt

import numpy as np
from scipy.linalg import expm

from ..electric_source import banks, read
from ..matched_supply import closed_plan


LOADS = (0, 18, 162)
COUNT = 11
STOPS = (1, 308)
TRIALS = 2**29
SEED = 1201
FLIGHT_SEED = 1213


def calibrate():
    a = banks.sample()
    report = read.analyse(a)
    response = report["panels"][0]["idle"]
    gain, clicks = closed_plan.gain(np.random.default_rng(1199))
    return dict(parked=a["panels"][0]["idle"], trials=a["trials"], colour=a["colour"],
                error=report["error"], unit=report["unit"], idle=response,
                gain=gain, neutral=clicks)


def forecast(cal):
    base, k = cal["idle"]["value"]
    db, dk = cal["idle"]["radius"]
    g, z = [sum(cal[key])/2 for key in ("gain", "unit")]
    dg, dz = [(cal[key][1]-cal[key][0])/2 for key in ("gain", "unit")]
    m = np.array([[g, -g], [-g, g+9*z]])
    h = np.zeros((5, 5))
    h[1:, 1:] = np.kron(m, np.eye(2))+np.kron(np.eye(2), m)+base*np.eye(4)
    h[0, 1] = h[1, 0] = k
    rows = []
    for n in LOADS:
        h[0, 0] = n*z
        u = expm(-1j*COUNT*h)[:, 0]
        eps = 2*COUNT*(dk+max(abs(n)*dz, db+4*dg+18*dz))+1e-8
        rows.append(dict(load=n, outcomes=(abs(u)**2).tolist(), tolerance=eps))
    return rows


def arrival(m, g, t):
    e = hypot(m, sqrt(2)*g)
    odd = np.cos(e*t)-1j*m/e*np.sin(e*t)
    return float(abs(np.exp(-1j*m*t)-odd)**2/4)


def flight(price, work, calibration):
    """Infer high-mode weight from one arm alone. Predict the unfiltered far excess."""
    g0, g1 = calibration["gain"]
    a, b = calibration["unit"]
    m, u = sum(price)/2, (price[1]-price[0])/2
    h0, h1 = 2*g0+9*a-price[1], 2*g1+9*b-price[0]
    if h0 <= price[1]:
        raise ValueError("Unresolved upper line")
    w = max(0., (work[0]-price[1])/(h1-price[0])), min(1., (work[1]-price[0])/(h0-price[1]))
    if w[0] > w[1]:
        raise ValueError("Work outside the two lines")
    g, h = (g0+g1)/2, (h0+h1)/2
    rows = []
    for t in STOPS:
        x, y = arrival(m, g, t), arrival(h, g, t)
        lo, hi = sorted((1-p)*x+p*y for p in w)
        eps = 2*t*(max(u, (h1-h0)/2)+(g1-g0)/sqrt(2))+1e-7
        rows.append(dict(tick=t, low_only=x, far=(lo-eps, hi+eps)))
    return dict(upper=w, rows=rows)
