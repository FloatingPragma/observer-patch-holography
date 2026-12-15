"""Transfer between independently phased banks using one common root and six paid pulses."""

from itertools import product
from math import hypot, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..pair_guide import plan, source
from . import handover, ports, release

SEED = 1321
COUNT_SEED = 1327
TRIALS = handover.TRIALS
X = np.array([[0, 1], [1, 0]])
W = np.diag([0., 9/PHASE_DENOMINATOR])


def paths():
    n = ports.bearings()
    adj = (n @ n.T > 0) & ~np.eye(12, dtype=bool)
    return [next((j, k, l, 0) for k, l in product(range(12), repeat=2)
                 if adj[j, k] and adj[k, l] and adj[l, 0]) for j in range(12)]


def pulse(phase):
    """Alternative home and tip at i, then at j. Resolve success without a path copy."""
    if abs(abs(phase)-1) > 1e-10:
        raise ValueError("A booked edge is missing")
    h = W+RATE*np.eye(2)
    u = -RATE*phase*X
    v = expm(-2j*np.block([[h, u.conj().T], [u, h]]))
    return X @ v[2:, :2], v[:2, :2]


def transfer(a, b):
    """Control the route by the starting address, erase that address on success."""
    result = np.zeros((24, 24), complex)
    refusals = np.zeros((6, 24, 24), complex)
    # The echoed root transfer is common to the address alternatives.
    send = handover.send(np.eye(24))[::12, ::12]
    for j, path in enumerate(paths()):
        ids = np.ix_([j, j+12], [j, j+12])
        x = np.eye(2)
        for start, links, walk in ((0, a, path), (3, b, path[::-1])):
            if start:
                x = send @ x
            for t, (m, n) in enumerate(zip(walk[:-1], walk[1:], strict=True)):
                ok, no = pulse(links[n, m])
                refusals[start+t][ids] = no @ x
                x = ok @ x
        result[ids] = x
    # Failed routes still carry j. Their rows are indexed by j and the final orbital.
    return result, refusals


def forecast(cal):
    """Use only the old gain and tip increment. Bound six independent pulse errors."""
    g = sum(cal["gain"])/2
    z = sum(cal["unit"])/2
    e = hypot(g, 4.5*z)
    p = (g*sin(2*e)/e)**12
    radius = 12*(cal["gain"][1]-cal["gain"][0]+4.5*(cal["unit"][1]-cal["unit"][0]))
    return p-radius-1e-8, p+radius+1e-8


def compare(a, b, h, dest, y):
    t, fail = transfer(a, b)
    sent = t @ y
    rate = np.linalg.norm(sent)**2
    sent /= sqrt(rate)
    rejected = [np.linalg.norm(f @ y)**2 for f in fail]
    copies = np.tile(np.eye(12), (2, 2))
    copied = np.trace(dest @ (copies*(sent @ sent.conj().T))).real
    return sent, dict(rate=float(rate), refusals=rejected, direct=handover.mean(dest, y),
                      received=handover.mean(dest, sent), copied=float(copied),
                      mismatch=float(np.linalg.norm(dest @ t-t @ h)))


def run():
    pair = source.Pair()
    cal = plan.calibrate()
    phases = np.random.default_rng(SEED)
    rng = np.random.default_rng(COUNT_SEED)
    rows = []
    for side in range(2):
        # The unknown phase choices affect contacts. No correction table is used.
        q = 3 if side else -3
        a = ports.links(q)
        b = ports.links(q, np.exp(2j*np.pi*phases.random(12)))
        h = release.generator(side, links=a)[:24, :24]
        dest = release.generator(side, links=b, settings=((-2, 1, 3), (-1, 0, 2))[side])[:24, :24]
        z = release.launch(pair, 162, side)[1]
        y, _ = handover.prepare(h, z)
        received, trial = compare(a, b, h, dest, y)
        _, altered = compare(a, b.conj(), h, dest.conj(), y)
        prob = trial["refusals"]+[trial["rate"]]
        counts = rng.multinomial(TRIALS, prob)
        rows.append(dict(side=side, counts=counts.tolist(), ordinary=trial, reversed=altered,
                         meter=handover.work(b, received, rng, cal),
                         delay=handover.delay(dest, received, cal["unit"], rng),
                         order=rng.multinomial(TRIALS, handover.orders(dest, received)).tolist()))
    return dict(seed=SEED, count_seed=COUNT_SEED, trials=TRIALS, expected=forecast(cal),
                error=handover.ERROR, rows=rows)
