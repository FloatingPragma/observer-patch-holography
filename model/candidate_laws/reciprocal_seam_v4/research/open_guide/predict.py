"""Two local traces predict unfiltered detections after a fourth receiver joins."""

from math import log, sqrt

import numpy as np
from scipy.linalg import block_diag

from ..native_pairs.frequency import half_angle
from . import lane

FIELDS = (0, -1)
TRAIN = ((2, 0, 1), (3, 1, -1))
STOPS = (0, 2, 7, 23, 71)
STEPS = 16384
SEED = 1031
TRIALS = 2_000_000


def infer(a, b):
    """Eliminate the common transfer rate using the two Neumann eigenvalues."""
    x, y = a
    z, w = b
    low = 2*z*z-3*y*y
    if low <= 0 or 6*x <= 4*w:
        raise ValueError("The shifts do not resolve a positive line")
    m = (low/(6*y-4*z), (2*w*w-3*x*x)/(6*x-4*w))
    gain = (sqrt((x*x+2*m[0]*x)/2), sqrt((y*y+2*m[1]*y)/2))
    return dict(m=m, gain=gain)


def sample(trials=8_000_000, seed=1021):
    """Read only one A port conditional on each successful injection."""
    k = len(lane.TIMES)*len(FIELDS)*len(TRAIN)
    error = sqrt(log(2*k/.01)/(2*trials))+5e-6
    rng = np.random.default_rng(seed)
    rows = []
    for f in FIELDS:
        readings = []
        for n, i, sign in TRAIN:
            _, p, logbook = lane.rates(n, f, i, lane.TIMES)
            if logbook["activation"]["leakage"] > 3e-7 or logbook["accept"] < .75:
                raise ValueError("Reference too far from the filled band")
            hits = rng.binomial(trials, p)
            interval = tuple(2*x for x in half_angle(sign*hits/trials, error))
            readings.append(dict(size=n, receiver=i, sign=sign, interval=interval,
                                 hits=hits.tolist(), ledger=logbook))
        fit = infer(*(r["interval"] for r in readings))
        rows.append(dict(field=f, traces=readings, **fit))
    return dict(trials=trials, seed=seed, rates=k, times=lane.TIMES, error=error, rows=rows)


def predicted_matrix(m, g):
    """Recover the one-body problem from the kinetic records. No bias input."""
    d = m*(2*g-m)/(g-m)
    contact = np.array([[g, -g], [-g, g+d]])
    sign = np.diag([1., -1.])
    h = block_diag(*(contact if i % 2 == 0 else -sign @ contact @ sign for i in range(7)))
    for i in range(6):
        block = (-1)**i*g*sign
        h[2*i:2*i+2, 2*i+2:2*i+4] = block
        h[2*i+2:2*i+4, 2*i:2*i+2] = block
    return h


def forecast(data):
    out = []
    for row in data["rows"]:
        a, b = row["m"]
        c, d = row["gain"]
        if not (.01 < a < b < .05 and .78 < c < d < .79):
            raise ValueError("Outside calibrated sensitivity range")
        h = predicted_matrix((a+b)/2, (c+d)/2)
        err = (4.01*(d-c)+2.3*(b-a))/2
        e, v = np.linalg.eigh(h)
        if e[5] > -.01 or e[6] < .01:
            raise ValueError("Unresolved occupation boundary")
        p = v[:, :6] @ v[:, :6].T
        free = np.eye(len(h))-p
        z = free[0, 0]
        for t in STOPS:
            y = (v*np.exp(-1j*e*t)) @ (v.T @ free[:, 0])
            hit = .5*(z*np.diag(p)+abs(y)**2)
            limit = 2.5*(err/.02+1e-6)+t*err+1e-8
            out.append(dict(field=row["field"], count=t, admitted=float(z/2),
                            hit=hit.tolist(), miss=(z/2-hit).tolist(), limit=limit))
    return out
