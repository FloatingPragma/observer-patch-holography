"""Launch the same charged difference by a phase turn at one holder."""

from math import cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ..filled_arms.meter import infer
from .release import EYE, wave

STOPS = (0, 1, 2, 7, 31, 127)


def forecast(moving, t):
    """No load or stationary clock from the pulse experiment enters the forecast."""
    fit = infer(moving)
    lo, hi = fit["pair"]
    a, b = fit["slope"]
    d, g = (lo+hi)/4, (a+b)/2
    lines = [sqrt(d*d + (2*g*cos(pi*k/6))**2) for k in range(6)]
    diagonal = sum(cos(w*t)-1j*d*sin(w*t)/w for w in lines)/6
    home = abs(np.exp(-1j*d*t)-2*diagonal)**2/6
    other = sum((1-(d/w)**2)*sin(w*t)**2 for w in lines)/9
    radius = t*((hi-lo)/4 + (b-a)) + 1e-10
    return dict(home=float(home), opposite=other, radius=float(radius))


def pulse(s, upper, hole, t):
    """Compare the complete seven-input banks, including the two stores."""
    fixed = s.spectators(upper)
    filled = fixed + [wave(1-upper), EYE[12]]
    extra = fixed + ([EYE[12], EYE[13]] if hole else [wave(upper), wave(1-upper)])
    kick = 1-upper if hole else upper
    u = expm(-1j*t*s.h)
    u[:, kick] *= -1

    def mean(columns):
        return (abs(u @ np.column_stack(columns))**2).sum(axis=1)

    ref, signal = mean(filled), mean(extra)
    added = (ref-signal) if hole else (signal-ref)
    return dict(ref=ref.tolist(), signal=signal.tolist(), home=float(added[kick]),
                opposite=float(added[1-kick:12:2].sum()),
                charge=float((ref-signal)[:12].sum()), store=float((ref-signal)[12:].sum()))


def compare(s, upper):
    moving = s.motion()
    return [dict(count=t, prediction=forecast(moving, t),
                 extra=pulse(s, upper, False, t), hole=pulse(s, upper, True, t)) for t in STOPS]
