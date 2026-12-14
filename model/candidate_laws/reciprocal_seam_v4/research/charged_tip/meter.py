"""Calibrations from neutral arrivals, a colour hold and one signed chart comparison."""

from math import acos, asin, atan2, pi, sqrt

import numpy as np

from ..chart_links import graph
from ..flux_turns.floor import binomial
from . import tip

TIMES = (2, 32, 512, 8192)


def apparatus():
    neutral = tip.cable(4)
    colour = tip.cable(1)
    x = tip.launch()[:graph.N]
    p, _ = graph.contacts()
    arrival = [float(abs(neutral.evolve(t)[1])**2) for t in (1, 63, 1023)]
    holds = [float(abs(np.exp(-1j*t*colour.electric).sum()/2)**2) for t in (128, 2048, 32768)]
    return arrival+holds+[float(np.linalg.norm(x+p @ x)**2/4)]


def interval(k, trials, tail):
    return [float(z) for z in binomial(k, trials, tail)]


def refine(early, duration, observed):
    """Intersect one measured cosine with a single resolved monotone branch."""
    j = int(duration*early[0]/pi)
    if int(duration*early[1]/pi) != j:
        raise ValueError("The longer exposure crosses a turning point")
    phase = sorted(acos(x) for x in observed)
    if j % 2:
        phase = [pi-x for x in reversed(phase)]
    late = [(pi*j+x)/duration for x in phase]
    lo, hi = max(early[0], late[0]), min(early[1], late[1])
    if lo > hi:
        raise ValueError("Inconsistent clocks")
    return lo, hi


def calibrate(hits, trials, tail):
    first, mid, last, colour, more, longest, ring = [interval(k, trials, tail) for k in hits]
    g = [asin(sqrt(x)) for x in first]
    for t, data in ((63, mid), (1023, last)):
        g = refine(g, 2*t, [1-2*p for p in data])
    d = [9*acos(2*x-1)/128 for x in reversed(colour)]
    for t, data in ((2048, more), (32768, longest)):
        d = refine(d, t/9, [2*p-1 for p in data])
    c = [2*x-1 for x in ring]
    if not (0 < g[0] <= g[1] and 0 < d[0] and 0 < c[0] <= c[1] < 1):
        raise ValueError("Inconsistent calibration")
    return dict(g=g, d=d, c=c)


def line(g, d, c):
    """Lower root in the subspace reached by a sharp spatial comparison."""
    w = sqrt(g*g+g*d*c+d*d/4)
    return g*d*(1-c)/(g+d/2+w)


def predict(cal):
    # The lowest eigenvalue increases with either positive price and decreases with c.
    return [line(cal["g"][j], cal["d"][j], cal["c"][1-j]) for j in (0, 1)]


def clock(rows, trials, tail):
    """Positive or negative phases near zero must use the same winding test."""
    lo, hi = -pi/2, pi/2
    for t, hits in zip(TIMES, rows, strict=True):
        (a, b), (u, v) = [interval(k, trials, tail) for k in hits]
        x, y = a+b-1, u+v-1
        radius = np.hypot(b-a, v-u)+1e-8
        if radius >= np.hypot(x, y):
            raise ValueError("No direction in the comparison")
        angle = atan2(y, x)
        width = asin(radius/np.hypot(x, y))
        allowed = []
        for j in range(-t//4, t//4+1):
            lower = max(lo, (angle+2*pi*j-width)/t)
            upper = min(hi, (angle+2*pi*j+width)/t)
            if lower <= upper:
                allowed.append((lower, upper))
        if len(allowed) != 1:
            raise ValueError("Missing or ambiguous clock reading")
        lo, hi = allowed[0]
    return lo, hi


def signs(x, label, hole):
    """Two difference ports and the outer occupation on different copies."""
    s, b = tip.contact(label, hole)
    return [float(np.linalg.norm(x-s @ x)**2/4),
            float(np.linalg.norm(b @ x)**2/4),
            float(np.linalg.norm(tip.LEAF @ x)**2)]


def price(hits, trials, tail, cal, charged):
    turn, home, leaf = [interval(k, trials, tail) for k in hits]
    return [2*cal["g"][k]*(turn[k]+home[k])+charged*cal["d"][k]*leaf[k]
            for k in (0, 1)]


def echoed(x, label, hole):
    out = []
    for t in TIMES:
        z = np.vdot(x, tip.comparison(t, label, 0, hole) @ x)
        if abs(z) > 1+1e-10:
            raise ValueError("Comparison norm exceeded the rounding allowance")
        out.append(np.clip([(1+z.real)/2, (1-z.imag)/2], 0., 1.))
    return out


def sample(trials=2_000_000, seed=773, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = 7+3*(3+2*len(TIMES))
    tail = risk/(2*rates)
    inputs = rng.binomial(trials, apparatus())
    cal = calibrate(inputs, trials, tail)
    rows = []
    for label, hole in ((5, False), (5, True), (4, False)):
        x, prep = tip.cool(label, hole=hole)
        bill = signs(x, label, hole)
        hits = rng.binomial(trials, bill)
        readings = rng.binomial(trials, echoed(x, label, hole))
        rows.append(dict(label=label, hole=hole, preparation=prep, probes=bill,
                         counts=hits.tolist(), timing=readings.tolist(),
                         work=price(hits, trials, tail, cal, label == 5),
                         clock=clock(readings, trials, tail)))
    return dict(trials=trials, risk=risk, seed=seed, rates=rates, inputs=inputs.tolist(),
                calibration=cal, predicted=predict(cal), times=TIMES, rows=rows)
