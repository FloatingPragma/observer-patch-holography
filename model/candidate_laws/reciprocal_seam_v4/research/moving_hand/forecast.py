"""Predict the charged observations using a neutral dimer and twelve release counts."""

from math import asin, pi, sin, sqrt

import numpy as np

from ..fixed_flight import training
from ..native_pairs.visit import neutral
from .instruments import N, PASSES, STOPS, TRIALS, WAVES, binomial, interval, multinomial

SEED = 1627
LONG = 4095
TOLERANCE = 2e-6


def calibration(rng, y):
    p = np.sum(abs(y[:12]+y[12:])**2, axis=1)/2
    return dict(tag=[binomial(rng, abs(neutral(t)[1, 0])**2) for t in (1, LONG)],
                bearings=multinomial(rng, p))


def read(tag, bearings):
    """Reject unresolved branches. The neutral gain is in [0, π/2]."""
    if len(tag) != 2 or len(bearings) != 13 or sum(bearings) != TRIALS:
        raise ValueError("Incomplete calibration")
    coarse, fine = [[asin(sqrt(p)) for p in interval(k)] for k in tag]
    turns = round(LONG*sum(coarse)/2/pi)
    if not (turns-.5)*pi < LONG*coarse[0] < LONG*coarse[1] < turns*pi:
        raise ValueError("Neutral beat alias")
    gain = [(turns*pi-p)/LONG for p in reversed(fine)]
    if not coarse[0] <= gain[0] <= gain[1] <= coarse[1]:
        raise ValueError("Inconsistent clocks")
    interval(bearings[-1])
    ordered = sorted(interval(k) for k in bearings[:12])
    p, q = ordered[-1], ordered[-2]
    if q[0] <= 0 or p[0] <= q[1]:
        raise ValueError("Unresolved peak")
    return gain, [1-sqrt(q[1]/p[0]), 1-sqrt(q[0]/p[1])]


def gap(g, r, k, bridge=1.):
    x = 5/32*sqrt(r*r+4*(bridge*sin(pi*k/16))**2)
    a = 4*sqrt(2)*sin(asin(x)/20)**2
    return g*a/(1+sqrt(2)+sqrt((1+sqrt(2))**2-a))


def local(g, r, t):
    """All forty energies contribute to the coherent, delayed return."""
    sites = np.arange(16)
    turn = np.arcsin(5/32*np.hypot(r, 2*np.sin(pi*sites/16)))
    angle = np.stack((turn, pi-turn))[:, :, None]+2*pi*np.arange(10)
    root = np.sqrt(3+2*sqrt(2)*np.cos(angle/10))
    d = g*(1+sqrt(2)+np.stack((-root, root)))
    f = (np.sinc(N*d/(2*pi))/np.sinc(d/(2*pi))*np.exp(-.5j*(N-1)*d))**PASSES
    amplitude = np.mean(f*np.exp(-1j*t*d), axis=(0, 1, 3))
    return (abs(np.fft.ifft(amplitude))**2/np.mean(abs(f)**2)).tolist()


def predict(raw):
    gain, ratio = read(**raw)
    g, r = (sum(pair)/2 for pair in (gain, ratio))
    lines = [[gap(a, b, k) for a, b in zip(gain, ratio, strict=True)] for k, _ in WAVES]
    return dict(gain=gain, ratio=ratio, lines=lines,
                returns=[local(g, r, t) for t in STOPS], tolerance=TOLERANCE)


def run():
    rng = np.random.default_rng(SEED)
    for side, y, _ in training.source():
        raw = calibration(rng, y)
        yield dict(side=side, counts=raw, prediction=predict(raw))
