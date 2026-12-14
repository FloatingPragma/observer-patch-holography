"""Calibrate with a colour and a neutral finger, then transfer one lower at a time."""

from functools import lru_cache
from math import acos, asin, log, sqrt

import numpy as np
from scipy.linalg import eigh

from ....reciprocal_seam.electric import ElectricField, swap_term
from ...dynamics import PHASE_DENOMINATOR, RATE
from ..internal_charge.balance import clock
from . import law

STOPS = 128
GAIN = RATE/64
RANGES = 65
ORIGIN = (0., 0., 0.)


@lru_cache(maxsize=RANGES)
def displacement(n):
    """Store the colour one link farther for each high flag. Its low position is 0."""
    if not isinstance(n, int) or n < 0:
        raise ValueError("Supply the number of enabled colour transfers")
    edges = [(i, i+1) for i in range(n)]
    s = ElectricField(edges)
    for i, j in edges:
        s.apply_term(i, j, swap_term(1, 0, s.read(i, j)))
    if any(s.read(i, j) != -s.read(j, i) for i, j in edges):
        raise ValueError("The colour readings disagree")
    return sum(int(s.read(i, j))**2 for i, j in edges)/PHASE_DENOMINATOR


def target(name, offset=0., idle=1):
    """The occupied reference at zero pitch fills the second set of seats."""
    h = law.operator(ORIGIN, offset=offset, idle=idle)
    n = len(h)//2
    v = law.light(finite=True)[:, 0]
    if name == "add":
        return h[:n, :n], v
    if name == "hole":
        return -h[n:, n:].T, v.conj()
    if name == "promote":
        # A pair holds one column on each rail. Reduce the 900-dimensional
        # product to the populated vertex eigenspaces before exponentiation.
        vals, u = eigh(h[:n, :n]-offset*np.eye(n))
        amps = u.conj().T @ v
        bins = np.unique(vals.round(10))
        probs = np.array([np.linalg.norm(amps[vals.round(10) == x])**2 for x in bins])
        energies = np.array([vals[vals.round(10) == x].mean() for x in bins])
        return (np.diag(np.add.outer(energies, energies).ravel()),
                np.sqrt(np.outer(probs, probs)).ravel())
    raise ValueError("Unknown store setting")


def expose(kernel, n, stops=STOPS, take=False):
    """Coherent high and low records, with a separate sum-port measurement."""
    h, v = kernel
    d = displacement(n)
    a = np.zeros((len(v)+1,)*2, complex)
    a[0, 0], a[1:, 1:] = d, h
    a[1:, 0], a[0, 1:] = GAIN*v, GAIN*v.conj()
    x = np.zeros(len(a), complex)
    if take:
        x[1:] = v
    else:
        x[0] = 1.
    before = float(np.vdot(x, a @ x).real)
    e, u = eigh(a)
    y = u @ (np.exp(-1j*stops*e)*(u.conj().T @ x))
    overlap = np.vdot(v, y[1:])
    plus = float(abs(y[0]+overlap)**2/2)
    minus = float(abs(y[0]-overlap)**2/2)
    low = float(np.vdot(y[1:], y[1:]).real)
    after = float(d*abs(y[0])**2 + np.vdot(y[1:], h @ y[1:]).real)
    switch = -GAIN*(plus-minus)
    if abs(after-before-switch) > 2e-11:
        raise ValueError("The disconnection account is incomplete")
    return dict(range=n, success=float(abs(y[0])**2) if take else low, plus=plus, minus=minus,
                missed=max(0., 1-plus-minus), switch=switch, store=d, before=before, after=after)


def scan(name, **kwargs):
    kernel = target(name, **kwargs)
    rows = [expose(kernel, n) for n in range(RANGES)]
    return dict(rows=rows, reverse=[expose(kernel, n, take=True) for n in range(RANGES)])


def calibration():
    neutral = clock()[1][0]
    path = (1+np.exp(-1j*STOPS*displacement(1)))/2
    return [neutral, float(abs(path)**2), float(np.sin(32*GAIN)**2)]


def interval(k, trials, error):
    return [max(0., k/trials-error), min(1., k/trials+error)]


def decode(counts, n, cal, trials, error):
    """Recover the conditional price from work, without a resonance approximation."""
    (p0, p1), (a0, a1), (b0, b1) = [interval(k, trials, error) for k in counts]
    if p0 <= .5:
        raise ValueError("Transfer unresolved")
    # The signal is the signed coherence, including misses of the analyser.
    _, (d0, d1), (g0, g1) = [interval(k, trials, error) for k in cal]
    prices = [n*acos(2*x-1)/STOPS for x in (d1, d0)]
    shifts = [asin(sqrt(z))*(b-a)/(32*p) for z in (g0, g1)
              for p in (p0, p1) for a, b in ((a0, b1), (a1, b0))]
    return [prices[0]+min(shifts), prices[1]+max(shifts)]


def sample(trials=2_000_000, seed=647, risk=.01, **kwargs):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    cal = rng.binomial(trials, calibration()).tolist()
    # Independent exploratory scans, then fresh precision banks at the selected n.
    error = sqrt(log(2*12/risk)/(2*trials))+1e-10
    records = {}
    for name in ("add", "hole", "promote"):
        s = scan(name, **kwargs)
        histogram = rng.binomial(2000, [r["success"] for r in s["rows"]])
        n = int(np.argmax(histogram))
        peak = s["rows"][n]
        p = [peak["plus"], peak["minus"], peak["missed"]]
        counts = [int(rng.binomial(trials, peak["success"])),
                  *rng.multinomial(trials, np.array(p)/sum(p))[:2].tolist()]
        records[name] = dict(peak=peak, reverse=s["reverse"][n], counts=counts,
                             search=histogram.tolist(), setting_trials=2000,
                             interval=decode(counts, n, cal, trials, error))
    return dict(rows=records, trials=trials, seed=seed, risk=risk, calibration=cal, error=error)
