"""Remove a common signed electric background from two opposite preparations."""

from math import hypot, log, sqrt

import numpy as np

from . import fringes
from .release import Release


def recover(rows, error):
    """Use only the two fringe tables. The background and the step are withheld."""
    if len(rows) != 2:
        raise ValueError("The same edge must be calibrated in opposite orientations")
    response, gains = [], []
    for table in rows:
        measured = fringes.read(table, error)
        light, heavy = (measured[key]["rest"] for key in ("light", "heavy"))
        diff = table[0, 0, 2]-table[0, 0, 3]
        if abs(diff) <= 2*error:
            raise ValueError("Cannot establish the sign of the electric difference")
        pair = [sqrt(a*b) for a, b in zip(light, heavy, strict=True)]
        response.append(pair if diff > 0 else [-pair[1], -pair[0]])
        gains.append([(heavy[0]-light[1])/2, (heavy[1]-light[0])/2])
    lo, hi = max(p[0] for p in gains), min(p[1] for p in gains)
    mean = np.mean(response, axis=0)
    if lo > hi or lo <= 0 or mean[0] <= 0:
        raise ValueError("Incompatible clock or unresolved ordinary step")
    return dict(signed=response, gain=(lo, hi), field=mean.tolist(),
                energy=(hypot(hi, mean[0])-hi, hypot(lo, mean[1])-lo))


def compare(bias, *, fork=True, stock=5, seed=311, trials=2_000_000, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    guides = [Release(fork=fork, stock=stock, bias=f) for f in (bias, -bias)]
    rows = np.array([fringes.rates(s) for s in guides])
    guard = 1e-10
    fit = recover(rows, guard)
    error = sqrt(log(2*rows.size/risk)/(2*trials))+guard
    hits = np.random.default_rng(seed).binomial(trials, np.clip(rows, 0, 1))
    return dict(seed=seed, trials=trials, risk=risk, hits=hits.tolist(), ideal=fit,
                cut=guides[0].q, bias=bias,
                sampled=recover(hits/trials, error))


def predict(calibration, first, second):
    """Transport a measured electric step by the square of the cut ratio."""
    if first == 0:
        raise ValueError("A neutral input cannot set the electric price")
    k = (second/first)**2
    a, b = calibration["field"]
    lo, hi = calibration["gain"]
    return hypot(k*a, hi)-hi, hypot(k*b, lo)-lo


def transfer(trials=2_000_000, seed=313, risk=.01):
    """Read the lower cut before opening its zero-background clock report."""
    from .source import prices

    colour = compare(2, stock=1, trials=trials, seed=seed, risk=risk/2)
    _, _, cut = prices(fork=True)
    prediction = predict(colour["sampled"], colour["cut"], cut)
    check = fringes.sample(Release(fork=True), trials, seed+1, risk/2)
    return dict(colour=colour, cut=cut, prediction=prediction, check=check)
