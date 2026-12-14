"""Withhold spin counts after a path pulse, including a long return."""

from math import cos, sin, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..internal_charge import loop
from ..internal_charge.contacts import SITES
from . import banks
from .guide import Guide

COUNTS = (1, 2, 64)


def forecast(d, g, a, signed):
    u = 2-cos(a)
    out = []
    for sign in (-1, 1):
        m = 1-sign*sin(a)
        power = g*g*(m*m+u*u) if signed else g*g*m*m
        w2 = d*d+power if signed else (d-g*u)**2+power
        out.append([power*(sin(t*sqrt(w2))/sqrt(w2))**2 for t in COUNTS])
    return np.array(out)


def observe(s, x):
    inputs = loop.launches(x, s.dim == 10)
    outputs = [expm_multiply(-1j*t*s.h, inputs) for t in COUNTS]
    return np.array([(abs(v[SITES*s.dim:])**2).sum(axis=0) for v in outputs]).T


def compare(tree, x=0, *, signed=True, full=False):
    d, g = banks.survey(Guide(tree, signed=signed))
    phase = loop.settings(tree, x)
    a = loop.infer_angle(loop.survey(phase, x), x)
    prediction = forecast(d, g, a, signed)
    observed = observe(Guide(tree, phase=phase, signed=signed, full=full), x)
    null = observe(Guide(tree, phase=phase, signed=signed, same=True), x)
    return dict(angle=a, forecast=prediction.tolist(), probabilities=observed.tolist(),
                same_order=null.tolist())
