"""Infer a delivered displacement without exposing route labels to the tally reader."""

from itertools import chain, combinations
from math import log, sqrt

import numpy as np

from . import banks, chart, lift

RISK = 1e-10
FLOOR = .45
CALIBRATION = 2**46
TRIPS = 2**34
LIMIT = 13952


def partition(d, n):
    """Use only for forecasts without an explicit contact list."""
    t = banks.SIGNS @ n
    if np.any((d+t) % 2) or max(abs(t)) > d:
        raise ValueError("Incompatible endpoint forecast")
    return (d+t)//2


def trials(rng, d, positive, p):
    """Total attempts, with all retries, separately for outward and return."""
    if d < 1 or d > LIMIT or np.any(positive < 0) or np.any(positive > d):
        raise ValueError("Delivery outside calibration")
    counts = np.column_stack((positive, d-positive))
    totals = np.full((len(counts), 2, 2), TRIPS*d, dtype=np.int64)
    for i, row in enumerate(counts):
        for j, k in enumerate(row):
            if k:
                for side in range(2):
                    totals[i, side] += rng.negative_binomial(TRIPS*int(k), p[j ^ side], 2)
    return totals


def readout(totals, frequencies):
    """Round unique integers only within the simultaneous error bars."""
    p = np.asarray(frequencies, dtype=float)
    delta = sqrt(log(2/RISK)/(2*CALIBRATION))
    if p.shape != (2,) or min(p-delta) < FLOOR or max(p) > 1:
        raise ValueError("Probability calibration failed")
    inverse = 1/p
    norm = np.array([inverse[0]-inverse[1], inverse.sum()])
    radius = sqrt(8*LIMIT*log(2/RISK)/(2*TRIPS))/FLOOR
    if radius > LIMIT/FLOOR or min(abs(norm)) <= 0:
        raise ValueError("No direction sensitivity")
    # Both banks together contain d positive and d negative contacts.
    errors = (2*radius+LIMIT*sum(delta/(p*(p-delta))))/abs(norm)
    if max(errors) >= .5:
        raise ValueError("Insufficient separation")
    means = totals.sum(axis=2)/(2*TRIPS)
    values = np.column_stack((means[:, 0]-means[:, 1], means.sum(axis=1)))/norm
    integers = np.rint(values).astype(int)
    residual = abs(values-integers)
    if np.any(residual > errors):
        raise ValueError("Inconsistent timing")
    t, lengths = integers.T
    d = int(lengths[0])
    if not (1 <= d <= LIMIT) or np.any(lengths != d) or np.any((d+t) % 2) or max(abs(t)) > d:
        raise ValueError("No common length")
    return d, t, float(residual.max()), tuple(map(float, errors))


def invert(t):
    if len(t) != 3 or np.any((sum(t)-t) % 2):
        raise ValueError("Unresolved direction")
    return (sum(t)-t)//2


def compare(rng, d, positive, p, frequencies):
    """No slot marks, expected length or direction are passed to either decoder."""
    fit = readout(trials(rng, d, positive[:3], p), frequencies)
    n = invert(fit[1])
    test = readout(trials(rng, d, positive[3:], p), frequencies)
    if test[0] != fit[0] or test[1][0] != sum(n):
        raise ArithmeticError("Withheld common polarity failed")
    return fit[0], n, max(fit[2], test[2]), fit[3]


def work(marks):
    costs, supplied = banks.bill(marks)
    neutral, neutral_supply = banks.bill(marks, tag=4)
    if neutral.any() or neutral_supply.any():
        raise ArithmeticError("Neutral delivery has a field cost")
    d = len(marks)
    t = banks.SIGNS @ banks.integral(marks)
    if not np.array_equal(costs, d+np.outer(2*t, [1, -1])):
        raise ArithmeticError("Delivered work failed")
    if not np.array_equal(supplied, 2*d+np.outer(t, [1, -1])):
        raise ArithmeticError("Positive charges failed")
    return invert((costs[:3, 0]-costs[:3, 1])//4)


def report():
    rng = np.random.default_rng(20261216)
    p = np.array([banks.pulse(5, f) for f in (3, -3)])
    frequencies = rng.binomial(CALIBRATION, p)/CALIBRATION
    errors, scanned = [], []
    for end, marks in chain(banks.central(), banks.distant()):
        positive = (banks.preloads(marks) > 0).sum(axis=1)
        d, n, miss, bars = compare(rng, len(marks), positive, p, frequencies)
        if (d != len(marks) or tuple(n) != chart.displacement(end)
                or not np.array_equal(n, work(marks))):
            raise ArithmeticError("Terminal readings disagree")
        scanned.append((end, d))
        errors.append(miss)
    # Reverse a shared direction on one of two deliveries to the same home.
    (a, short), (b, long) = list(banks.central())[:2]
    corrupted = [-short[0], *short[1:]]
    counts = (banks.preloads(corrupted) > 0).sum(axis=1)
    _, wrong, miss, _ = compare(rng, len(short), counts, p, frequencies)
    if a != b or not np.array_equal(wrong, work(corrupted)) or tuple(wrong) == tuple(work(long)):
        raise ArithmeticError("Wrong orientation escaped the second route")
    errors.append(miss)
    # Synthetic forward predictions. Only the original ranges and addresses were read.
    _, delays, positions, _ = lift.panel()
    for i, j in combinations(range(len(positions)), 2):
        delta = positions[j]-positions[i]
        length = int(delays[i, j])
        d, n, miss, _ = compare(rng, length, partition(length, delta), p, frequencies)
        if d != length or not np.array_equal(n, delta):
            raise ArithmeticError("Synthetic forward calculation failed")
        errors.append(miss)
    return dict(paths=len(scanned), distinct=len(set(k for k, _ in scanned)),
                links=sum(d for _, d in scanned), reversed=wrong.tolist(),
                synthetic=28, frequencies=frequencies.tolist(), bars=bars,
                largest_error=max(errors), union=(2+8*len(errors))*RISK,
                primary_timeout=2*LIMIT*2**-64, pulse_timeout=2*LIMIT*(1-min(p))**64)


if __name__ == "__main__":
    print(banks.controls())
    print(report())
