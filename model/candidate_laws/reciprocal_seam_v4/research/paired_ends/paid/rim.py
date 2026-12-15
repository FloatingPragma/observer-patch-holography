"""Weigh a synthetic tracer from rim bearings and independently booked work."""

import argparse
import json
from functools import lru_cache
from math import pi, sqrt

import numpy as np
from scipy.special import roots_legendre

from . import detector as d, read, source

STEP = .15
START = .45


@lru_cache(maxsize=8)
def rule(order):
    z, weights = roots_legendre(order)
    return (1+z)/2, weights/2


def profile(x, strength):
    return 1+strength*x**2*(1-x**2)


def bearing(sines, strength, ratio, order=64):
    """First exit on a flat optical ball. ratio is squared rim mass over energy."""
    if not (0 <= strength <= .4 and 0 <= ratio <= .5):
        raise ValueError("Outside calibrated chord controls")
    sines = np.asarray(sines)
    if np.any(~np.isfinite(sines) | (sines <= 0) | (sines >= 1)):
        raise ValueError("Use interior launch sines")
    z, weights = rule(order)
    stop = np.arccos(sines)
    target = sines[..., None]/np.cos(stop[..., None]*z)
    lo, hi = np.zeros_like(target), np.ones_like(target)
    for _ in range(54):
        x = (lo+hi)/2
        w = x*np.sqrt((1-ratio*profile(x, strength)**2)/(1-ratio))
        lo, hi = np.where(w < target, x, lo), np.where(w >= target, x, hi)
    x = (lo+hi)/2
    n = profile(x, strength)
    slope = 2*strength*x**2*(1-2*x**2)
    jacobian = 1-ratio*n*slope/(1-ratio*n**2)
    return 2*stop*np.sum(weights/jacobian, axis=-1)


def rate(strength, ratio, order=128):
    """The angular threshold is uniform on [0,2π]. Use b = cos(t)."""
    z, weights = rule(order)
    t = z*pi/2
    angles = bearing(np.cos(t), strength, ratio, order=order)
    return float(weights @ (np.sin(2*t)*angles)/4)


def radial_label(a, strength, ratio, order=96):
    """Recover the common inward depth from the two-dimensional rim survey."""
    a = np.asarray(a)
    if not np.all((0 < a) & (a < 1)):
        raise ValueError("Use an interior threshold")
    z, weights = rule(order)
    # A quadratic approach to b=1 removes the endpoint square root.
    scale = np.arccosh(1/a)
    b = a[..., None]*np.cosh(scale[..., None]*(1-z*z))
    return scale/pi*((2*z*bearing(b, strength, ratio, order=order)) @ weights)


def interval(c, e):
    return c-e, c+e


def linear(coefficients, values):
    parts = [sorted([a*l, a*h]) for a, (l, h) in zip(coefficients, values, strict=True)]
    return tuple(map(sum, zip(*parts)))


def divide(a, b):
    if b[0] <= 0 <= b[1]:
        raise read.Unresolved("Denominator contains zero")
    values = [x/y for x in a for y in b]
    return min(values), max(values)


def infer(records, step):
    """Use a light reading and three slow readings. No speeds, distances or energy zero."""
    if not np.isfinite(step) or step <= 0:
        raise ValueError("Need a positive calibrated work increment")
    p, e = read.frequency(records)
    if p.shape != (4,):
        raise ValueError("Require one light and three slower comparisons")
    contrasts = [interval(v-p[0], w+e[0]) for v, w in zip(p[1:], e[1:], strict=True)]
    if not (all(lo > 0 for lo, _ in contrasts) or all(hi < 0 for _, hi in contrasts)):
        raise read.Unresolved("No common signed bending contrast")
    inv = [divide((1, 1), y) for y in contrasts]
    b = linear((-1.5, 2, -.5), inv)
    c = linear((.5, -1, .5), inv)
    energy = divide(b, tuple(2*x for x in c))
    if energy[0] <= 0:
        raise read.Unresolved("No positive starting energy")
    squared = linear((1, -1), [[x*x for x in energy], divide(inv[0], c)])
    if squared[0] <= 0 or sqrt(squared[1]) >= energy[0]:
        raise read.Unresolved("No resolved massive branch")
    forecast = divide((1, 1), linear((1, -3, 3), inv))
    return dict(start=[x*step for x in energy], mass=[sqrt(x)*step for x in squared],
                predicted=linear((1, 1), [interval(p[0], e[0]), forecast]))


def replay():
    rng = np.random.default_rng(4077605819)
    reports, counts = [], []
    for mass in (source.spectrum(8)[0]*256, .25):
        for strength in (.4, .2, 0.):
            ratios = [0., *((mass/(START+j*STEP))**2 for j in (0, 1, 2, 3, 2))]
            rates = np.array([rate(strength, r) for r in ratios])
            trials = np.column_stack((np.full(len(rates), d.TRIALS, dtype=np.int64),
                                      rng.binomial(d.TRIALS, rates)))
            info = dict(injected=mass, strength=strength)
            counts.append(dict(**info, records=trials))
            try:
                result = infer(trials[:4], STEP)
            except read.Unresolved as exc:
                reports.append(dict(**info, unresolved=str(exc)))
                continue
            for key, raw in zip(("held", "missed"), trials[4:], strict=True):
                span = interval(*read.frequency(raw))
                result[key] = dict(rate=span, match=read.intersects(span, result["predicted"]))
            reports.append(dict(**info, **result))
    return reports, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    print(json.dumps(dict(summary=reports, records=data) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
