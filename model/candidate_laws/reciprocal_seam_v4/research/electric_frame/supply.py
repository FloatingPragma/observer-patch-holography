"""One occupied slot, an unprepared address and a colour displaced by n links."""

from math import acos, asin, ceil, log, sqrt

import numpy as np
from scipy.linalg import eigh

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..charged_words.words import N, group
from ..flux_turns.floor import binomial
from ..turn_pairs import store
from . import contact

COUNTS = (128, 256, 512, 1024)
WIDTH = 128
LIMIT = ceil(2*RATE*PHASE_DENOMINATOR)


def load(n, counts, seat=0, hole=False):
    """Evolve the high record coupled to just one seat of the full zero pattern."""
    h = np.zeros((N+1, N+1), complex)
    h[0, 0] = store.displacement(n)
    h[1:, 1:] = contact.price().T if hole else contact.price()
    h[seat+1, 0] = h[0, seat+1] = store.GAIN
    e, u = eigh(h)
    return (np.exp(-1j*np.outer(counts, e))*u[0].conj()) @ u.T


def scan(rng, trials=50_000, risk=.01):
    """Cover the full comparison bandwidth. Select a resolved majority transfer."""
    rates = np.array([1-abs(load(n, COUNTS)[:, 0])**2 for n in range(LIMIT+1)])
    k = rng.binomial(trials, np.clip(rates, 0, 1))
    error = sqrt(log(2*k.size/risk)/(2*trials))+1e-10
    resolved = np.argwhere(k/trials-error > .5)
    if not len(resolved):
        raise ValueError("No resolved transfer")
    n, i = map(int, resolved[0])
    if np.max(k[:n]/trials, initial=0.)+error >= .5:
        raise ValueError("An earlier range could also transfer a majority")
    return dict(trials=trials, risk=risk, error=error, hits=k.tolist(),
                range=n, count=COUNTS[i], stops=COUNTS)


def delayed(h, x, d):
    """Two uniform delay banks with a common electric reference and all refusals."""
    e, u = eigh(h)
    v = x.copy()
    refusals = []
    for _ in range(2):
        t = 1
        while t < WIDTH:
            y = u @ (np.exp(-1j*t*(e-d))*(u.conj().T @ v))
            miss = (v-y)/2
            refusals.append(dict(delay=t, probability=float(np.vdot(miss, miss).real),
                                  work=float(np.vdot(miss, h @ miss).real)))
            v = (v+y)/2
            t *= 2
    return v, refusals


def experiment(n, stops, *, hole=False, seat=0):
    """Store and guide records, including the analyser failures after transfer."""
    d = store.displacement(n)
    h = contact.price().T if hole else contact.price()
    y, = load(n, (stops,), seat, hole)
    x = y[1:]
    plus, minus = [float(abs(y[0]+s*x[seat])**2/2) for s in (1, -1)]
    switch = store.GAIN*(minus-plus)
    low = float(np.vdot(x, x).real)
    z, refused = delayed(h, x, d)
    kept = float(np.vdot(z, z).real)
    rejected = sum(b["work"] for b in refused)
    z /= sqrt(kept)
    price = float(np.vdot(z, h @ z).real)
    if (abs(kept+sum(b["probability"] for b in refused)-low) > 1e-10
            or abs(kept*price+rejected-d*low-switch) > 1e-10):
        raise ValueError("Missing energy or weight in the two-output records")
    return z, dict(range=n, count=stops, transfer=low, missed=1-low, plus=plus, minus=minus,
                   switch=switch, raw=d+switch/low, kept=kept, refused=refused,
                   rejected=rejected, price=price, width=float(np.linalg.norm(h @ z-price*z)),
                   central=float(np.vdot(z, group().z @ z).real))


def read(k, n, trials, tail):
    """Inversion of measured flags. No spectral formula is used for the retained mean."""
    p, q, b = [binomial(r, trials, tail) for r in k[:3]]
    g = [asin(sqrt(x)) for x in p]
    d = [n*acos(2*x-1)/store.STOPS for x in reversed(q)]
    gain = [asin(sqrt(x))/32 for x in b]
    low, kept, plus, minus, reject = [binomial(r, trials, tail) for r in k[3:]]
    if kept[0] <= 0:
        raise ValueError("No resolved acceptance")
    changes = [r*(x-y) for r in gain for x, y in ((minus[0], plus[1]), (minus[1], plus[0]))]
    left = d[0]*low[0]+min(changes)-2*g[1]*reject[1]
    right = d[1]*low[1]+max(changes)-2*g[0]*reject[0]
    prices = [v/y for v in (left, right) for y in kept]
    return [min(prices), max(prices)]


def sample(trials=2_000_000, seed=683, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    survey = scan(rng)
    n = survey["range"]
    tail = risk/32
    rows = []
    for hole in (False, True):
        _, r = experiment(n, survey["count"], hole=hole)
        probs = [*store.calibration(), r["transfer"], r["kept"], r["plus"],
                 r["minus"], r["rejected"]/(2*RATE)]
        hits = rng.binomial(trials, probs).tolist()
        rows.append(dict(hole=hole, hits=hits, interval=read(hits, n, trials, tail), **r))
    return dict(trials=trials, seed=seed, risk=risk, survey=survey, rows=rows)
