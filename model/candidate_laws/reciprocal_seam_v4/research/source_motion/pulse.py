"""Calorimetry from the switch at the end of a charged pulse on two receivers."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ..electric_source import banks, read
from ..native_pairs import clocks
from . import guide, motion, physical, wiring

SIZE = 2
STOPS = (8, 24)
HOLDS = 6


def annihilate(x):
    """Destroy the registered orbital with all occupied interchange signs."""
    words = np.arange(1 << len(x))
    a = np.zeros((len(words),)*2, complex)
    for i, z in enumerate(x):
        if z:
            codes = words[(words >> i) & 1 == 1]
            signs = [(-1)**int(v & ((1 << i)-1)).bit_count() for v in codes]
            a[codes ^ (1 << i), codes] = np.conj(z)*np.asarray(signs)
    return a


def instrument(x):
    """Select the uniform A and conjugate B ports after the pulse."""
    n = len(x)
    a = annihilate(np.r_[x, np.zeros(n)])
    b = annihilate(np.r_[np.zeros(n), x.conj()])
    pair = (b @ a).conj().T
    return b, pair


def flags(b, pair, words, y):
    full = np.zeros(len(b), complex)
    full[words] = y
    prob = float(np.linalg.norm(b @ full)**2)
    weight = float(np.vdot(y, y).real)
    result = [[prob, weight-prob, 0.]]
    for mark in (1, 1j):
        z = mark*(pair @ full)+np.conj(mark)*(pair.conj().T @ full)
        bright = float(np.linalg.norm(z)**2)
        sign = float(np.vdot(full, z).real)
        result.append([(bright+sign)/2, (bright-sign)/2, weight-bright])
    if np.min(result) < -1e-10:
        raise ValueError("Invalid pair sign")
    return np.clip(result, 0., 1.)


def experiment(f, phase, *, copy=False, **settings):
    orbital, _ = guide.prepare(f)
    port = guide.beam(0, orbital, SIZE)
    b, pair = instrument(port)
    result = []
    for net in (0, 1):
        words, rank, _ = physical.basis(SIZE, net)
        length = np.asarray(wiring.lengths(SIZE, net))
        launch = np.zeros(len(words), complex)
        if net:
            launch[rank[1 << np.arange(len(port))]] = port
        else:
            launch[rank[0]] = 1.
        off, on = [physical.operator(f, SIZE, net, phase=p, **settings).toarray()
                   for p in (1., phase)]
        before = float(np.vdot(launch, (on-off) @ launch).real)
        rows = []
        for t in STOPS:
            y = expm(-1j*t*on) @ launch
            paid = float(np.vdot(y, (off-on) @ y).real)+before
            rise = float(np.vdot(y, off @ y).real-np.vdot(launch, off @ launch).real)
            if abs(rise-paid) > 1e-10:
                raise ValueError("Unbalanced pulse")
            if copy:
                p = sum(flags(b, pair, words, y*(length == value)) for value in set(length))
            else:
                p = flags(b, pair, words, y)
            if np.max(abs(p.sum(axis=1)-1)) > 1e-10:
                raise ValueError("A supply branch is absent")
            rows.append(dict(rates=p/p.sum(axis=1, keepdims=True), work=paid))
        result.append(rows)
    return result


def estimate(k, trials, eps, strength, dial):
    """Use only the two occupation banks, switch quadratures and calibrations."""
    rates = np.asarray(k)/trials
    x = rates[0]-rates[1]
    p = x[0, 0]
    if p <= 2*eps:
        raise ValueError("No resolved blocking of the partner")
    signs = x[1:, 0]-x[1:, 1]
    z = 1-np.exp(-1j*HOLDS*sum(dial)/2)
    a, e = strength
    w = -a*(z.real*signs[0]+z.imag*signs[1])
    radius = 4*eps*a*(abs(z.real)+abs(z.imag))
    radius += 2*(e*abs(z)+(a+e)*HOLDS*(dial[1]-dial[0])/2)
    if w <= radius:
        raise ValueError("No positive excess work")
    low = (w-radius)/(2*(p+2*eps))
    high = (w+radius)/(2*(p-2*eps))
    return dict(blocked=(p-2*eps, p+2*eps), work=(w-radius, w+radius), even=(low, high))


def sample(trials=8_000_000, seed=983, **settings):
    cal = read.analyse(banks.sample())["panels"][0]["idle"]
    gain = (cal["value"][1], cal["radius"][1])
    dial = clocks.sample()["angle"]
    rng = np.random.default_rng(seed)
    rates = 2*len(motion.FIELDS)*len(STOPS)*2*3*3
    eps = sqrt(log(2*rates/.01)/(2*trials))+1e-10
    rows = []
    for f in motion.FIELDS:
        for hand in (1, -1):
            i = 0 if hand == 1 else 1
            plate = clocks.electric()[i, i]**HOLDS
            empty, extra = experiment(f, plate, **settings)
            for t, a, b in zip(STOPS, empty, extra, strict=True):
                k = [[rng.multinomial(trials, p).tolist() for p in y["rates"]] for y in (a, b)]
                signed = dial if hand == 1 else (-dial[1], -dial[0])
                inferred = estimate(k, trials, eps, gain, signed)
                rows.append(dict(field=f, hand=hand, count=t, hits=k,
                                 switches=[a["work"], b["work"]], **inferred))
    return dict(trials=trials, seed=seed, rates=rates, error=eps, gain=gain, dial=dial, rows=rows)
