"""Read the current after a phase step on the emitted line."""

from math import acos, asin, cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ..turning_scale import frame as f
from ..two_lane import counts, guide, reader
from . import handoff, portal

ANGLES = (pi/8, pi/3)
TESTS = [(pi/6, pi/8, -pi/9), *(tuple(np.roll([pi/4, -pi/6, 0.], i)) for i in range(3))]
DELAYS = (3, 7, 11, 17, 26)
M = 1j*f.LEFT[0]


def push(angles, t, scale, *, neutral=False):
    """Use the routed comparisons, with a separate control on the six axial terms."""
    routes = list(f.comparisons(np.asarray(angles)*2/pi, 0 if neutral else f.Q))
    h = routes[0]+scale*sum(routes[1:])
    return expm(-.5j*t*f.G*(h+h.conj().T))


def trial(w, bank, line, scale, rng):
    s = (-1)**bank
    v = f.port(bank, line)
    u, _ = handoff.pulse(bank, line, handoff.LEFT)
    y = guide.apply(block_diag(w, 1-bank), u)
    p = s*(1-bank-y[-1, -1].real)
    x = y[:4, -1]
    win = y[:4, :4]+s*np.outer(x, x.conj())/p
    blank = w[:4, :4]

    def compare(effect, flight):
        port = flight.conj().T @ effect @ flight
        return [counts.draw(rng, weight*np.trace(port @ a).real)
                for weight, a in ((p, win), (1., blank))]

    def signs(axis, theta, t):
        current = sin(theta)*f.B+cos(theta)*f.AXES[axis]
        step = push(theta*np.eye(3)[axis], t, scale)
        return [compare((f.I+a*current)/4, step) for a in (1, -1)]

    loaded = compare(np.outer(v, v.conj()), f.I)
    neutral = push([pi/3, 0., 0.], 1, 1., neutral=True) @ v
    opposite = (f.I-s*M)/2
    tick = counts.draw(rng, np.vdot(neutral, opposite @ neutral).real)
    axes = [[[[signs(j, sign*b, t) for sign in (1, -1)]
              for t in (1, 2, 4)] for b in ANGLES] for j in range(3)]
    held = [[compare(opposite/2, push(b, t, scale)) for t in DELAYS] for b in TESTS]
    return dict(bank=bank, line=line, admitted=counts.draw(rng, p), loaded=loaded,
                tick=tick, axes=axes, held=held)


def sample(w, rng):
    return [dict(setting=label, **trial(w, bank, line, scale, rng))
            for bank, line in portal.PORTS
            for label, scale in (("matched", 1.), ("reduced", .75))]


def times(a, x):
    return reader.times((a, a), x)


def root(x):
    if x[0] <= 0:
        raise ValueError("Unresolved positive response")
    return [sqrt(t) for t in x]


def energy(a, b, t):
    z = counts.ratio(b, times(2, a))
    if not 0 < z[0] <= z[1] < 2:
        raise ValueError("Unresolved angle")
    return [acos(x-1)/(2*t) for x in reversed(z)]


def frequency(readings, angle, charge, delta):
    def contrast(pair):
        return counts.difference(*map(delta, pair))
    a, b, c = [counts.ratio(counts.difference(*map(contrast, x)), times(sin(angle), charge))
               for x in readings]
    early, late = energy(a, b, 1), energy(b, c, 2)
    if early[1] >= pi/4 or not counts.overlap(early, late):
        raise ValueError("Mismatched current periods")
    coefficient = counts.ratio(times(2, reader.times(b, b)), counts.difference(times(4, b), c))
    return reader.times(late, late), coefficient


def fit(axis, charge, delta):
    records = [frequency(v, b, charge, delta) for b, v in zip(ANGLES, axis, strict=True)]
    left, right = [row[0] for row in records]
    x, y = [2*(1-cos(b)) for b in ANGLES]
    slope = times(1/(y-x), counts.difference(right, left))
    rest = counts.difference(left, times(x, slope))
    product = root(reader.times(rest, slope))
    for square, amplitude in records:
        if not counts.overlap(amplitude, counts.ratio(product, square)):
            raise ValueError("Current amplitude fails the dispersion test")
    return rest, slope


def prediction(rest, slope, angles, t, *, mixed=True):
    r = 1-np.cos(angles)
    d = 2*sum(r)
    if mixed:
        d += 2*(r @ np.roll(r, 1))
    kinetic = times(d, slope)
    price = reader.plus(rest, kinetic)
    band = root(price)
    centre = sin(t*reader.midpoint(band))**2
    spread = t*reader.half(band)
    return reader.times(counts.ratio(kinetic, price), [centre-spread, centre+spread])


def read(record):
    admitted = counts.bounds(record["admitted"])

    def delta(pair):
        return counts.difference(counts.ratio(counts.bounds(pair[0]), admitted), counts.bounds(pair[1]))

    s = (-1)**record["bank"]
    charge = times(s, delta(record["loaded"]))
    speed = [asin(sqrt(x)) for x in counts.bounds(record["tick"])]
    axes = [fit(axis, charge, delta) for axis in record["axes"]]
    result = []
    for rest, slope in axes:
        inertia = counts.ratio(root(rest), slope)
        result.append(dict(price=root(rest), inertia=inertia,
                           equivalent=reader.times(inertia, reader.times(speed, speed))))
    misses = []
    for mixed in (True, False):
        count = 0
        for b, trials in zip(TESTS, record["held"], strict=True):
            for t, pair in zip(DELAYS, trials, strict=True):
                observed = counts.ratio(times(2*s, delta(pair)), charge)
                count += int(not counts.overlap(observed, prediction(*axes[0], b, t, mixed=mixed)))
        misses.append(count)
    return dict(setting=record["setting"], bank=record["bank"], line=record["line"],
                charge=charge, speed=speed, axes=result, misses=misses)
