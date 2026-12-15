"""Measure the price of disconnecting the occupied guide by separate local comparisons."""

from math import asin, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ..charged_tip import meter
from ..native_pairs import visit
from ..opposed_tips.prediction import colour
from ...dynamics import PHASE_DENOMINATOR, RATE
from . import lane
from .words import Book, mean

STOPS = (1, 23)


def calibrate(trials, rng):
    delivery = [abs(visit.neutral(t)[1, 0])**2 for t in (1, 63, 1023)]
    k = rng.binomial(trials, delivery)
    a, b, c = [meter.interval(x, trials, .01/6) for x in k]
    gain = [asin(sqrt(x)) for x in a]
    for t, p in ((63, b), (1023, c)):
        gain = meter.refine(gain, 2*t, [1-2*v for v in p])
    return dict(gain=gain, neutral=k.tolist(), colour=colour())


def pairs(book, i, j):
    left = np.flatnonzero((book.occupied[:, i] == 1) & (book.occupied[:, j] == 0))
    right = book.labels[book.words[left] ^ (1 << i) ^ (1 << j)]
    between = book.occupied[left, i+1:j].sum(axis=1)
    return left, right, 1-2*(between % 2)


def split(book, x, sense=1):
    """Move the filled pair one contact aside, split on the empty seats and restore."""
    y = x.copy()
    for start, angle in ((2, pi/2), (0, sense*pi/4), (2, -pi/2)):
        for i in (start, start+1):
            a, b, sign = pairs(book, i, i+2)
            c, s = np.cos(angle), sign*np.sin(angle)
            y[a], y[b] = c*y[a]-s*y[b], s*y[a]+c*y[b]
    return y


def inputs(f, sense):
    signal, prep = visit.prepare(f)
    base, live = Book(2, 0), Book(2, 1)
    x = np.zeros(len(base.words), complex)
    x[base.labels[12]] = 1.
    y = np.zeros(len(live.words), complex)
    y[live.labels[[13, 14]]] = signal
    y = split(live, y, -sense)
    prep["admitted"] = lane.strict()["accepted"]*prep["kept"]
    return ((base, x), (live, y)), prep


def probes(book, state):
    """Each row gives probabilities for plus, minus and zero of one local instrument."""
    p = abs(state)**2
    rows = []
    for j in range(3):
        a, b, _ = pairs(book, 2*j, 2*j+1)
        marked = book.occupied[:, 2*j:2*j+2].sum(axis=1) == (0 if j == 1 else 2)
        odd = sum(abs(state[a]-state[b])**2)/2+p[marked].sum()
        tip = p @ book.occupied[:, 2*j+1]
        rows.extend([(odd, 0.), (tip, 0.)])
    for i in range(4):
        a, b, sign = pairs(book, i, i+2)
        other = sign*state[b]
        rows.append((sum(abs(state[a]+other)**2)/2, sum(abs(state[a]-other)**2)/2))
    rates = np.asarray(rows)
    out = np.column_stack((rates, 1-rates.sum(axis=1)))
    if np.min(out) < -1e-10:
        raise ValueError("Invalid local measurement")
    return np.clip(out, 0., 1.)


def weights(f, gain, field):
    d = (1+2*f/3)*field
    return np.array([2*gain, d, 2*gain, -d, 2*gain, d, gain, -gain, -gain, gain])


def release(f, t, sense=1):
    arms, prep = inputs(f, sense)
    readings = []
    for book, x in arms:
        h = book.generator(f)
        y = expm(-1j*t*h.toarray()) @ x
        p = probes(book, y)
        bill = (p[:, 0]-p[:, 1]) @ weights(f, RATE, 9/PHASE_DENOMINATOR)
        if abs(bill-2*RATE-mean(h, x)) > 1e-10:
            raise ValueError("Switch readings miss part of the energy")
        readings.append(p)
    return np.array(readings), prep


def price(k, trials, f, calibration):
    """Independent banks allow one concentration bound on the weighted sum."""
    signed = (k[:, :, 0]-k[:, :, 1])/trials
    contrast = signed[1]-signed[0]
    estimates = []
    for g in calibration["gain"]:
        for d in calibration["colour"]["field"]:
            w = weights(f, g, d)
            span = w.copy()
            span[6:] *= 2
            radius = sqrt(log(2*len(STOPS)*2/.01)*np.dot(span, span)/trials)
            estimates.extend([contrast @ w-radius, contrast @ w+radius])
    return float(min(estimates)), float(max(estimates))


def sample(trials=32_000_000, seed=1039):
    rng = np.random.default_rng(seed)
    calibration = calibrate(trials, rng)
    rows = []
    for f in (0, -1):
        for t in STOPS:
            p, prep = release(f, t)
            k = np.array([[rng.multinomial(trials, row) for row in bank] for bank in p])
            measured = price(k, trials, f, calibration)
            rows.append(dict(field=f, count=t, hits=k.tolist(), preparation=prep, work=measured))
    return dict(trials=trials, seed=seed, calibration=calibration, rows=rows)
