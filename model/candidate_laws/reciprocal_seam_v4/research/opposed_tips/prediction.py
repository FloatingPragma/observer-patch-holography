"""Predeclare local electric loads and predict each occupied port from the current fit."""

from math import acos

import numpy as np
from scipy.linalg import expm

from ..charged_tip import meter, tip
from . import push

SITES = 3
TARGET = 1
FREE = 1
ON = 16
AFTER = (0, 64, 256)
HANDS = (1, -1)


def colour(trials=2_000_000, seed=821):
    """Measure the field scale with a colour on a separate bare contact."""
    times = (128, 2048, 32768)
    cable = tip.cable(1)
    rates = [float(abs(sum(np.exp(-1j*t*cable.electric))/2)**2) for t in times]
    hits = np.random.default_rng(seed).binomial(trials, rates)
    intervals = [meter.interval(x, trials, .01/6) for x in hits]
    d = [9*acos(2*x-1)/times[0] for x in reversed(intervals[0])]
    for t, row in zip(times[1:], intervals[1:], strict=True):
        d = meter.refine(d, t/9, [2*x-1 for x in row])
    return dict(times=times, trials=trials, seed=seed, hits=hits.tolist(), field=d)


def small(m, g, d, hand):
    """Three holders, two terminal signs per holder, one calibrated impulse."""
    eye = np.eye(SITES)
    b = g*(eye-np.roll(eye, hand, axis=0))
    h = np.block([[m*eye, b], [b.T, -m*eye]])
    plate = np.diag(np.tile(eye[TARGET], 2))
    start = np.eye(2*SITES)[:, [3, 4, 5, 0]]
    first = expm(-1j*FREE*h) @ start
    second = expm(-1j*ON*(h+d*plate)) @ first
    rows = []
    for t in AFTER:
        x = expm(-1j*t*h) @ second
        occupied = abs(x)**2
        ref = occupied[:, :SITES].sum(axis=1)
        loaded = occupied.sum(axis=1)
        rows.append(dict(wait=t, rates=[ref.tolist(), loaded.tolist()]))
    return rows


def predict(current, calibration):
    """Unitary Duhamel bounds apply to each occupied projector as well as a single column."""
    out = []
    g, h = current["gain"]
    a, b = calibration["field"]
    for row in current["rows"]:
        m, n = row["rest"]
        for hand in HANDS:
            rows = small((m+n)/2, (g+h)/2, (a+b)/2, hand)
            for item in rows:
                t = FREE+ON+item["wait"]
                item["error"] = t*((n-m)/2+h-g)+ON*(b-a)/2+1e-7
            out.append(dict(field=row["field"], hand=hand, records=rows))
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(predict(push.sample(), colour()), indent=2))
