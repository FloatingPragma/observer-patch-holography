"""Swap with a neutral upper, hold both fields, and read the complete return."""

from math import asin, atan2, cos, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ...dynamics import RATE, Sector
from ..charged_words.words import N
from . import contact, supply

STOPS = (1, 8, 64)


def bridge(f):
    return Sector([(0, 1)], {0: 5, 1: 4}, [f])


def echo(v, f, t, mechanism="cut"):
    """Keep the guide address at 0. Only its material label changes during the pulses."""
    s = bridge(f)
    eye = np.eye(N)
    base = np.kron(np.diag(s.electric), eye)
    pulse = np.kron(s.hamiltonian, eye)
    on = base+block_diag(contact.price(5, mechanism), contact.price(4, mechanism))
    x = np.r_[v, 0*v]
    values = []
    before = base
    for h, length in ((pulse, 1), (on, t), (pulse, 1), (base, 0)):
        values.append(float(np.vdot(x, (h-before) @ x).real))
        if length:
            x = expm(-1j*length*h) @ x
        before = h
    p = float(np.linalg.norm(x[N:])**2)
    if abs(sum(values)-p*(s.electric[1]-s.electric[0])) > 1e-10:
        raise ValueError("A field or switch was omitted")
    return dict(field=f, count=t, upper=p, switches=values)


def comparison(f, t):
    """Use only the calibrated phases on the isolated v4 contact."""
    s = bridge(f)
    u = expm(-1j*s.hamiltonian)
    amp = float(abs(u[1, 0]*u[0, 0])**2*2)
    phase = float(t*(s.electric[1]-s.electric[0])-np.angle(u[1, 1]/u[0, 0]))
    return amp, phase


def infer(hits, trials, error):
    lo, hi = -2*RATE, 2*RATE
    for t, (a, b) in zip(STOPS, hits, strict=True):
        amp, phase = comparison(0, t)
        x = ((a+b)/(2*trials*amp)-1)/cos(phase)
        y = (b-a)/(2*trials*amp*sin(phase))
        radius = error/amp*np.hypot(1/cos(phase), 1/sin(phase))
        if radius >= np.hypot(x, y):
            raise ValueError("Unresolved neutral comparison")
        angle = atan2(y, x)
        width = asin(radius/np.hypot(x, y))
        intervals = []
        for j in range(-t, t+1):
            left = max(lo, (angle+2*pi*j-width)/t)
            right = min(hi, (angle+2*pi*j+width)/t)
            if left <= right:
                intervals.append((left, right))
        if len(intervals) != 1:
            raise ValueError("Ambiguous return clock")
        lo, hi = intervals[0]
    return lo, hi


def sample(charge, trials=2_000_000, seed=719, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    v, _ = supply.experiment(charge["range"], charge["count"])
    rng = np.random.default_rng(seed)
    error = sqrt(log(16/risk)/(2*trials))+5e-5
    banks = [[echo(v, f, t) for f in (0, -3)] for t in STOPS]
    hits = rng.binomial(trials, [[r["upper"] for r in row] for row in banks])
    lo, hi = infer(hits, trials, error)
    held = []
    for f in (-1, -2):
        t = 7
        a, b = comparison(f, t)
        center = a*(1+cos(t*(lo+hi)/2+b))
        margin = a*t*(hi-lo)/2
        actual = echo(v, f, t)
        measured = int(rng.binomial(trials, actual["upper"]))
        if abs(measured/trials-center) > error+margin:
            raise ValueError("The other field preparation rejected the return")
        held.append(dict(actual=actual, hits=measured, interval=[center-margin, center+margin]))
    return dict(trials=trials, seed=seed, risk=risk, error=error, input=banks,
                hits=hits.tolist(), gap=[lo, hi], held=held,
                contrast=echo(v, 0, 4), control=echo(v, 0, 4, "word"))
