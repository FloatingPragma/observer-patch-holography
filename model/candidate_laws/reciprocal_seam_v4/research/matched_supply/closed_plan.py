"""Two local undriven traces forecast a coherent reversal without any parked donor."""

from itertools import product
from math import asin, log, sqrt

import numpy as np
from scipy.linalg import expm

from ..charged_tip import meter
from ..native_pairs import frequency, visit
from ..open_guide.balance import pairs
from .closed import Closed

SETTINGS = ((0, 0), (-1, 0), (0, 1), (2, -1))
NEUTRAL = (1, 63, 1023, 16383, 262143, 4194303)
TRIALS = 16_000_000
SEED = 1097
STOPS = (3, 11, 37, 113, 311)
HANDS = tuple(product((1, -1), repeat=2))
TEST_SEED = 1103


def gain(rng):
    k = rng.binomial(TRIALS, [abs(visit.neutral(t)[1, 0])**2 for t in NEUTRAL])
    intervals = [meter.interval(x, TRIALS, .01/(2*len(NEUTRAL))) for x in k]
    g = [asin(sqrt(x)) for x in intervals[0]]
    for t, p in zip(NEUTRAL[1:], intervals[1:], strict=True):
        g = meter.refine(g, 2*t, [1-2*v for v in p])
    return tuple(g), k.tolist()


def signs(guide, i):
    """Separate the two field orientations at count two."""
    a, b, _ = pairs(guide.book, i, i+1)
    rates = []
    for j, x in enumerate(guide.inputs((1, 1))):
        y = guide.evolve(x, j, [2])[0]
        u, v = [float(np.linalg.norm(y[a]+s*y[b])**2/2) for s in (1, -1)]
        rates.append([u, v, 1-u-v])
    return rates


def infer(tip, mark, g, error, hole):
    diff = (tip[1]-tip[0])/TRIALS
    omega = tuple(2*x for x in frequency.half_angle(diff if hole else -diff, 2*error))
    x = (mark[1]-mark[0]) @ np.array([1., -1., 0.])/TRIALS
    if x <= 4*error:
        raise ValueError("Unresolved field orientation")
    a, b = omega
    low, high = g
    if a <= 2*high:
        raise ValueError("No price above a neutral split")
    d = (sqrt(a*a-4*high*high), sqrt(b*b-4*low*low))
    m = (low+(d[0]-b)/2, high+(d[1]-a)/2)
    return dict(gap=omega, price=d, rest=m, tip=tip.tolist(), sign=mark.tolist())


def sample():
    rng = np.random.default_rng(SEED)
    g, neutral = gain(rng)
    count = len(SETTINGS)*2*2*(len(frequency.TIMES)+3)
    eps = sqrt(log(2*count/.01)/(2*TRIALS))+1e-7
    rows = []
    for trial, fields in enumerate(SETTINGS):
        c = Closed(*fields)
        raw = c.positions(frequency.TIMES)
        inputs = []
        for i in (4, 6):
            k = rng.binomial(TRIALS, np.clip(raw[:, :, i+1], 0., 1.))
            q = np.array([rng.multinomial(TRIALS, r) for r in signs(c, i)])
            inputs.append(infer(k, q, g, eps, i == 6))
        rows.append(dict(trial=trial, left=inputs[0], right=inputs[1]))
    return dict(seed=SEED, trials=TRIALS, gain=g, neutral=neutral, count=count, error=eps, rows=rows)


def predict(data):
    """Use only the two measured tips, the neutral gain and the common bridge prescription."""
    rows = []
    g = data["gain"]
    for row in data["rows"]:
        left, right = row["left"], row["right"]
        a, b = left["price"], right["price"]
        u = sum(g)/2
        contact = np.array([[u, -u], [-u, u]])
        x = contact+np.diag([0., sum(a)/2])
        y = contact+np.diag([0., sum(b)/2])
        bridge = sqrt(2)*u*np.eye(2)
        odd = np.block([[x, bridge], [bridge, -y]])
        width = (4*(g[1]-g[0])+max(a[1]-a[0], b[1]-b[0]))/2
        stops = []
        for t in STOPS:
            p = expm(-1j*t*odd)
            l = [expm(-1j*t*x)[0, 0], p[0, 0]]
            r = [expm(1j*t*y)[0, 0], p[2, 2]]
            for first, second in HANDS:
                z = l[int(first < 0)].conjugate()*r[int(second < 0)]
                stops.append(dict(tick=t, hands=(first, second), signal=[z.real, z.imag],
                                  limit=2*t*width+1e-7))
        total = [sum(v) for v in zip(left["rest"], right["rest"], strict=True)]
        rows.append(dict(trial=row["trial"], total=total, stops=stops))
    return rows
