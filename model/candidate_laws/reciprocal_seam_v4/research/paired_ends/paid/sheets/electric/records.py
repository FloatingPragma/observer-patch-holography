"""Synthetic counter totals on fresh trials. Keep the failed offers and work tail."""

import numpy as np

from .. import ORIGIN, bench, store
from . import TRIALS, contact

PREPARATIONS = ("empty", "sea", "loaded", "orthogonal")


def draw(rng, probability):
    p = np.asarray(probability)
    if np.min(p) < -1e-13 or np.max(p) > 1+1e-13:
        raise ValueError("Invalid probability")
    return rng.binomial(TRIALS//16, p.clip(0, 1), size=(16,)+p.shape).sum(axis=0)


def attempts(rng, admission, count):
    if not .007 < admission < 1:
        raise ValueError("Outside the offer range")
    # Repeat to the same accepted count. Each refusal is a new copy.
    return rng.negative_binomial(TRIALS//16, admission, size=(count, 16)).sum(axis=1).tolist()


def visit(spec, rng, state, splitting):
    echo = draw(rng, contact.echoes(spec, state, splitting))
    result = dict(echo=echo.tolist())
    taps = echo.size
    if state != "empty":
        rates, mean = contact.work(spec, state)
        flip = contact.flip_probability()
        # First record the joint flip and pointer bins. Add the source loss
        # back before binning. An idle visitor costs zero on the target.
        counts = rng.multinomial(TRIALS//16, np.r_[flip*rates, 1-flip], size=16)
        result["resolved"] = counts.sum(axis=0).tolist()
        # On three independent runs compare target gain, visitor change
        # and store loss against a uniform threshold on [-1, 511].
        costs = flip*np.array([mean, -splitting, mean-splitting])
        result["balance"] = draw(rng, (1+costs)/512).tolist()
        taps += 4
    if state in ("loaded", "orthogonal"):
        result["refusals"] = attempts(rng, spec.admission, taps)
    return result


def release(array, side, radius, rng, change="common", splitting=.5):
    spec = contact.spectrum(array, side, radius, change)
    readings = {state: visit(spec, rng, state, splitting) for state in PREPARATIONS}
    # Fresh copies of the independent switch calibration. All visits at
    # zero surface pitch have the same direct price under the slow control.
    readings["direct"] = bench.sample(rng, 2*store.measures(array, side, ORIGIN, False)-1)
    # Offer balance measures admission, and the cost of successful offers
    # and refusals separately, including signed events outside the gate.
    direct = spec.admission*side*(spec.energy[spec.selected]+array.fee)
    cost = np.array([direct, spec.offer[-1]-direct, spec.offer[-1]])
    readings["offer"] = draw(rng, np.r_[spec.admission, (1+cost)/512]).tolist()
    return readings
