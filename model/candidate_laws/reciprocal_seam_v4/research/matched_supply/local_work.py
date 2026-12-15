"""Meter the excess of each half separately on a matched filtered preparation."""

from math import log, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..native_pairs import visit
from ..open_guide.balance import calibrate, pairs
from .closed import Closed
from .closed_plan import SETTINGS

STOPS = (1, 23)


def prepare(c, fields, *, spread=True):
    """The lower at A and the remaining single at B use the same local delay comparison."""
    (a, pa), (b, pb) = [visit.prepare(f) for f in fields]
    blank = c.inputs((1, 1))[0]
    pair = np.zeros_like(blank, dtype=complex)
    base = c.book.blank-(3 << 6)
    for i, u in enumerate(a):
        for j, v in enumerate(b[::-1]):
            pair[c.book.labels[base+(1 << (4+i))+(1 << (6+j))]] = u*v
    if spread:
        for r in range(2):
            c.fork(pair, (1, 1), seat=r)
    paid = pa["kept"]*pb["kept"]
    refused = 1-pa["kept"]+pa["kept"]*(1-pb["kept"])
    if abs(paid+refused-1) > 1e-10 or abs(np.linalg.norm(pair)-1) > 1e-10:
        raise ValueError("Missing filter output")
    return (blank, pair), dict(left=pa, right=pb, accepted=paid, refused=refused)


def instruments(c, x, side):
    b = c.book
    p = abs(x)**2
    rows = []
    first = 3*side
    for j in range(first, first+3):
        a, d, _ = pairs(b, 2*j, 2*j+1)
        marked = b.occupied[:, 2*j:2*j+2].sum(axis=1) == (0 if j % 2 else 2)
        odd = sum(abs(x[a]-x[d])**2)/2+p[marked].sum()
        tip = p @ b.occupied[:, 2*j+1]
        rows.extend([(odd, 0.), (tip, 0.)])
    for i in range(2*first, 2*first+4):
        a, d, sign = pairs(b, i, i+2)
        other = sign*x[d]
        rows.append((sum(abs(x[a]+other)**2)/2, sum(abs(x[a]-other)**2)/2))
    rates = np.asarray(rows)
    out = np.column_stack((rates, 1-rates.sum(axis=1)))
    if np.min(out) < -1e-10:
        raise ValueError("A local sign did not normalize")
    return np.clip(out, 0., 1.)


def weights(side, fields, g, q):
    a, b = [(1+2*f/3)*q for f in fields]
    if side == 0:
        return np.array([2*g, a, 2*g, -b, 2*g, a, g, -g, -g, g])
    return np.array([2*g, -b, 2*g, a, 2*g, -b, -g, g, g, -g])


def bounds(k, trials, side, fields, calibration):
    counts = (k[:, :, 0]-k[:, :, 1])/trials
    estimates = []
    for g in calibration["gain"]:
        for q in calibration["colour"]["field"]:
            w = weights(side, fields, g, q)
            value = (counts[1]-counts[0]) @ w
            span = w.copy()
            span[6:] *= 2
            radius = sqrt(log(4*len(SETTINGS)*len(STOPS)/.01)*np.dot(span, span)/trials)
            estimates.extend([value-radius, value+radius])
    return float(min(estimates)), float(max(estimates))


def sample(trials=32_000_000, seed=1109):
    rng = np.random.default_rng(seed)
    cal = calibrate(trials, rng)
    rows = []
    for trial, fields in enumerate(SETTINGS):
        c = Closed(*fields)
        inputs, logbook = prepare(c, fields)
        arms = [c.evolve(x, j, STOPS) for j, x in enumerate(inputs)]
        checks = []
        for i, t in enumerate(STOPS):
            for side in (0, 1):
                p = np.array([instruments(c, x[i], side) for x in arms])
                w = weights(side, fields, RATE, 9/PHASE_DENOMINATOR)
                bills = (p[:, :, 0]-p[:, :, 1]) @ w
                source = logbook[("left", "right")[side]]
                if abs(bills[1]-bills[0]-source["energy"]) > 1e-10:
                    raise ValueError("The half-guide work disagrees with the local filter")
                k = np.array([[rng.multinomial(trials, x) for x in bank] for bank in p])
                reading = bounds(k, trials, side, fields, cal)
                checks.append(dict(tick=t, side=side, hits=k.tolist(), price=reading))
        rows.append(dict(trial=trial, preparation=logbook, checks=checks))
    return dict(seed=seed, trials=trials, calibration=cal, rows=rows)
