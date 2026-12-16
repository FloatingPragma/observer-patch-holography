"""Keep the first occupation record, undo the pulse on that copy and ask again."""

import numpy as np

from .. import motion
from . import shutter


def joint(miss, stay):
    """Outcomes in each row and column are missing, present."""
    both = miss*stay
    return np.array([[both, miss-both], [both, 1-miss-both]])


def measure(receiver, reading, costs, rng):
    angle = reading["count"]*(costs[1]-costs[0])/2
    table = []
    for miss, ratio in zip(reading["rates"], [np.cos(angle)**2, np.sin(angle)**2], strict=True):
        stay = 1-(1-receiver["stay"])*ratio
        rates = joint(miss, stay)
        if rates.min() < 0:
            raise ValueError("Incompatible stay and miss rates")
        counts = rng.multinomial(motion.COPIES, rates.ravel()).reshape(2, 2)
        if max(abs(counts/motion.COPIES-rates).ravel()) > motion.pad():
            raise ValueError("History outside the counting allowance")
        table.append(dict(rates=rates, counts=counts))
    return dict(stop=reading["count"], trials=table)


def loss(counts):
    """Condition on the observed number of first misses before bounding the rate."""
    n = sum(counts[0])
    if not n:
        raise ValueError("No resolved first misses")
    err = np.sqrt(np.log(2/motion.RISK)/(2*n))+shutter.ROUND
    return np.clip(counts[0, 1]/n+np.array([-err, err]), 0., 1.)


def bands(reading):
    return np.array([loss(item["counts"]) for item in reading["trials"]]).T


def trial(shots, costs, rng):
    training = {j: measure(shots["first"], shots["training"][j], costs, rng) for j in (1, 8)}
    reading = shutter.from_bands({j: bands(t) for j, t in training.items()})
    zero = measure(shots["other"], shots["zero"], costs, rng)
    blank = loss(zero["trials"][0]["counts"])
    forecast = shutter.extrapolate(blank, reading["interval"])
    held = measure(shots["other"], shots["held"], costs, rng)
    low, high = bands(held)
    if np.any((low > forecast[1]) | (high < forecast[0])):
        raise ValueError("The disturbed record missed its reserved prediction")
    # Keep the first instrument, replace its output by a fresh copy of the input
    # to the inverse (the unmeasured outgoing state). It returns S for certain.
    reload = [item["counts"].sum(axis=1) for item in held["trials"]]
    if max(high) >= 1 or any(row[0] == 0 for row in reload):
        raise ValueError("Reloaded and continuing detectors are unresolved")
    return dict(training=training, reading=reading, zero=zero, forecast=forecast, held=held,
                observed=[low, high], reload_present=reload)
