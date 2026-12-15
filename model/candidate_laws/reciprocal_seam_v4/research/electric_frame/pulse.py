"""An ordinary neutral comparison with a coherent charge route at each end."""

from functools import lru_cache
from math import asin, atan2, cos, log, pi, sin, sqrt
from operator import index

import numpy as np
from scipy.stats import binom

from ...dynamics import Sector
from ..charged_words.words import N, group
from ..turn_pairs.vertex import physical
from . import axis, contact

TRANSITIONS = 3072
COUNTS = (1, 4, 16, 64, 256, 1024)
HELD = (3, 7)


@lru_cache(maxsize=1)
def routes():
    """Balanced side and vertex inputs. Transform only the far end of the edge."""
    w = group()
    h = axis.fixed()[1]
    direct = np.array([w.table[k, w.table[:, h]] for k in physical()])
    return direct, np.argsort(direct, axis=1)


def start(x):
    return np.broadcast_to(x, (2, 12, N))/sqrt(24)


def encode(v, inverse=False):
    """Use matched three-count slots for either sign of the measured charge."""
    direct, back = routes()
    phase = contact.tick(3 if inverse else 1)
    target = np.take_along_axis(v[1], direct if inverse else back, axis=1)
    return np.stack((v[0], phase*target))


def swap(v):
    return encode(encode(v, True)[::-1])


def same(v):
    return np.broadcast_to(v.mean(axis=(0, 1)), v.shape)


def compression():
    """Read the side symmetry on sharp inputs, including the direction register."""
    return np.column_stack([swap(start(x)).sum(axis=(0, 1))/sqrt(24) for x in np.eye(N)])


def distribution(c, steps=TRANSITIONS):
    """Even sign changes return the controller. Retain at least 3/4 agreements."""
    if index(steps) < 2 or steps % 2:
        raise ValueError("End on the controller after whole pairs of readings")
    r = np.arange(0, steps+1, 2)
    same_sign = binom.pmf(r, steps, (1-c)/2)
    kept = float(sum(same_sign[4*r <= steps]))
    back = float(sum(same_sign))
    return dict(kept=kept, other_return=back-kept, away=1-back)


def prepare():
    """Evaluate the complete filter probabilities for a sharp identity input."""
    values, u = np.linalg.eigh(compression())
    bins = []
    highest = values > .5
    for c in np.unique(np.round(values, 10)):
        use = abs(values-c) < 1e-9
        weight = float(np.linalg.norm(u[0, use])**2)
        bins.append(dict(response=float(values[use].mean()), weight=weight,
                         **distribution(float(values[use].mean()))))
    x = u[:, highest] @ u[0, highest].conj()
    total = sum(row["weight"]*row["kept"] for row in bins)
    wrong = sum(row["weight"]*row["kept"] for row in bins if row["response"] <= .5)
    if sum(highest) != 2 or wrong >= total*1e-20:
        raise ValueError("The preparation is unresolved")
    # Use the dominant component for the propagation. The reader bounds the remainder.
    return x/np.linalg.norm(x), dict(steps=TRANSITIONS, bands=bins, kept=total,
                                     refused=1-total, contamination=wrong/total)


@lru_cache(maxsize=1)
def neutral():
    edge = Sector([(0, 1)], {0: 4, 1: 0}, [0])
    return np.column_stack([edge.evolve(1, v) for v in np.eye(2)])


def visit(v, reflect=True, bills=None):
    """One edge pulse, then two counts on a neutral finger outside the input port."""
    x = encode(v, True)
    y = (neutral() @ x.reshape(2, -1)).reshape(x.shape)
    z = encode(y)
    p = same(z)
    if bills is not None:
        # Enter and leave each comparison at zero live coupling. Prices here are in 2g.
        switches = [float(np.linalg.norm(v[1])**2),
                    float(np.linalg.norm(x[0]-x[1])**2/2),
                    float(np.linalg.norm(y[1])**2),
                    float(np.linalg.norm(z-p)**2) if reflect else 0.]
        off = [float(np.linalg.norm(x[1])**2),
               float(np.linalg.norm(y[0]-y[1])**2/2),
               float(np.linalg.norm(z[1])**2), switches[3]]
        if np.max(np.abs(np.subtract(switches, off))) > 1e-10:
            raise ValueError("A live contact changed its own mean work")
        bills.append(switches)
    return p+contact.tick(2)*(z-p) if reflect else z


def observe(x, counts, reflect=True):
    """Two idle comparisons and the controller output on fresh copies."""
    initial = v = start(x)
    rows, bills = [], []
    for t in range(1, max(counts)+1):
        v = visit(v, reflect, bills)
        if t in counts:
            a = np.vdot(initial, v)
            rows.append(dict(visits=t, real=float((1+a.real)/2), imag=float((1+a.imag)/2),
                             last_switches=bills[-1], total_on=float(np.sum(bills)),
                             returned=float(np.linalg.norm(same(v))**2)))
    return rows


def infer(data, error):
    """Track the larger phase with a bound on the other component at every visit."""
    lo, hi = 0., pi/2
    for t, (a, b) in zip(COUNTS, data, strict=True):
        x, y = 2*a-1, 1-2*b
        radius = sqrt(8)*error
        length = np.hypot(x, y)
        if length <= radius:
            raise ValueError("The interference direction is unresolved")
        angle = atan2(y, x)
        width = asin(radius/length)+asin((sqrt(2)-1)/(sqrt(2)+1))
        ranges = []
        for j in range(t//4+2):
            left = max(lo, (angle+2*pi*j-width)/t)
            right = min(hi, (angle+2*pi*j+width)/t)
            if left <= right:
                ranges.append((left, right))
        if len(ranges) != 1:
            raise ValueError("Ambiguous or inconsistent clock")
        lo, hi = ranges[0]
    return lo, hi


def forecast(t, rate, cost):
    """Bound the return from a measured work fraction, before timing the cycle."""
    g0, g1 = rate
    c0, c1 = (1-2*y for y in reversed(cost))
    if not 0 < c0 <= c1 < 1 or not 0 < g0 <= g1 < pi/2:
        raise ValueError("The two calibration readings are unresolved")
    d0, d1 = pi/2-asin(sin(g1)*c1), pi/2-asin(sin(g0)*c0)
    z = sin(t*(d0+d1)/2)**2
    margin = t*(d1-d0)/2
    low = sin(g0)**2*(1-c1**2)/sin(d1)**2
    high = sin(g1)**2*(1-c0**2)/sin(d0)**2
    return (max(0., 1-high*min(1., z+margin)), 1-low*max(0., z-margin))


def sample(trials=2_000_000, seed=733, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    x, prep = prepare()
    v = start(x)
    negative = float(np.linalg.norm(v-swap(v))**2/4)
    transfer = float(abs(neutral()[1, 0])**2)
    n = 2+2*len(COUNTS)+len(HELD)+1
    error = sqrt(log(2*n/risk)/(2*trials))+1e-8
    calibration = rng.binomial(trials, [transfer, negative])
    r, a = calibration/trials
    rate = [asin(sqrt(k)) for k in (r-error, r+error)]
    price = (a-error, a+error)
    work = (2*rate[0]*price[0], 2*rate[1]*price[1])
    predicted = [forecast(t, rate, price) for t in HELD]
    rows = observe(x, COUNTS)
    hits = rng.binomial(trials, [[row["real"], row["imag"]] for row in rows])
    phase = infer(hits/trials, error)
    checks = observe(x, HELD)
    tested = rng.binomial(trials, [row["returned"] for row in checks])
    for (lo, hi), hit in zip(predicted, tested, strict=True):
        if not lo-error <= hit/trials <= hi+error:
            raise ValueError("The work reading failed to predict the return")
    first = int(rng.binomial(trials, rows[0]["returned"]))
    return dict(trials=trials, seed=seed, risk=risk, error=error, preparation=prep,
                matched_counts_per_visit=9,
                calibration=calibration.tolist(), work=work, negative=negative,
                visits=rows, hits=hits.tolist(), first=first, phase=phase, forecast=predicted,
                held=checks, observed=tested.tolist(), idle=observe(x, (1, 2, 4), False))
