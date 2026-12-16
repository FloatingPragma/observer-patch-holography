"""Infer a spatial response from charge counts on initially vacant comparison arrays."""

from itertools import combinations

import numpy as np

from .. import motion
from .pulse import MIXED

# Extra allowance in a transfer amplitude, apart from the Taylor truncation.
NUMERIC = 1e-11


def strength(matrix):
    return float(np.linalg.norm(matrix)/np.sqrt(2))


def amplify(s, n):
    if n < 1 or n % 2 == 0:
        raise ValueError("An odd number of forward and reverse counts is needed")
    return np.sin(n*np.arcsin(s))


def observe(matrix, rng):
    """Two independent counts. Choose the precision from the coarse charge return."""
    s = strength(matrix)

    def read(n):
        hits = int(motion.draw(rng, amplify(s, n)**2))
        p = hits/motion.COPIES
        lo, centre, hi = np.sin(np.arcsin(np.sqrt(np.clip(
            p+motion.pad()*np.array([-1., 0., 1.]), 0., 1.)))/n)
        return dict(n=n, hits=hits, value=centre,
                    low=max(0., lo-NUMERIC), high=hi+NUMERIC)

    coarse = read(15)
    n = next(n for n in range(127, 13, -2) if n*np.arcsin(coarse["high"]) < 1.3)
    fine = read(n)
    if max(coarse["low"], fine["low"]) > min(coarse["high"], fine["high"]):
        raise ValueError("Disjoint transfer readings")
    return dict(**fine, coarse=coarse)


def measure(pulses, rng):
    singles = [observe(a, rng) for a in pulses]
    sums = [observe((pulses[i]+pulses[j])/2, rng)
            for i, j in combinations(range(len(pulses)), 2)]
    return dict(singles=singles, sums=sums)


def decode(records):
    """Recover G from scalar returns. No position map or spinor matrix enters."""
    s = records["singles"]
    diagonal = np.array([a["value"]**2 for a in s])
    g = np.diag(diagonal)
    e = np.diag([max(a["high"]**2-v, v-a["low"]**2) for v, a in zip(diagonal, s)])
    for (i, j), a in zip(combinations(range(len(s)), 2), records["sums"], strict=True):
        p = a["value"]**2
        g[i, j] = g[j, i] = 2*p-(diagonal[i]+diagonal[j])/2
        e[i, j] = e[j, i] = (e[i, i]+e[j, j])/2+2*max(a["high"]**2-p, p-a["low"]**2)
    return g, e


def cosine(g, e, v):
    """Compare v with each of the first three directions by interval division."""
    a, b = (g @ v)[:3], (e @ abs(v))[:3]
    c, d = v @ g @ v, abs(v) @ e @ abs(v)
    y, z = np.diag(g)[:3], np.diag(e)[:3]
    if c <= d or np.min(y-z) <= 0:
        raise ValueError("Unresolved charge response")
    value = a/np.sqrt(y*c)
    bounds = np.array([(a+r*b)/np.sqrt((y+t*z)*(c+t*d))
                       for r in (-1, 1) for t in (-1, 1)])
    return value, np.max(np.abs(bounds-value), axis=0)


def predict(g, e, remainder):
    """Input is the three-axis calibration only, with an amplitude remainder by direction."""
    if g.shape != (3, 3) or e.shape != g.shape:
        raise ValueError("The fourth direction is reserved")
    lowest = np.linalg.eigvalsh(g)[0]-np.linalg.norm(e, 2)
    if lowest <= 0:
        raise ValueError("Three directions were not resolved")
    predicted, width = cosine(g, e, MIXED)
    magnitude = np.sqrt(MIXED @ g @ MIXED-abs(MIXED) @ e @ abs(MIXED))
    extra = 2*(1+np.linalg.norm(MIXED, 1))*remainder/magnitude
    return dict(floor=lowest, value=predicted, count=width, remainder=extra)


def trial(pulses, rng, remainder=0.):
    records = measure(pulses[:3], rng)
    g, e = decode(records)
    prediction = predict(g, e, remainder)
    # Reserve both the strength and all three sums containing the fourth command.
    check = dict(singles=records["singles"]+[observe(pulses[3], rng)], sums=[])
    prior = iter(records["sums"])
    for i, j in combinations(range(4), 2):
        check["sums"].append(next(prior) if j < 3 else observe((pulses[i]+pulses[j])/2, rng))
    full, error = decode(check)
    actual, width = cosine(full, error, np.eye(4)[3])
    return dict(readings=check, gram=g, radius=e, prediction=prediction, observed=actual,
                observed_error=width, error=np.abs(prediction["value"]-actual),
                combined=prediction["count"]+prediction["remainder"]+width,
                euclidean=np.abs(actual-MIXED)-width)
