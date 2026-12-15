"""Meter the source, both arms and both delays on separate preparations."""

from math import log, sqrt

import numpy as np
from scipy.stats import binom

from ..balanced_tip.echo import exposure
from ..open_guide import return_clock
from . import plan, source

DELAYS = 96
OFFSETS = return_clock.OFFSETS
SHIFTS = (0., 1/108)


def ranges(x, r):
    return x-r, x+r


def ratio(a, b):
    if b[0] <= 0:
        raise ValueError("Unresolved production")
    return min(x/y for x in a for y in b), max(x/y for x in a for y in b)


def signs(pair, trial):
    blank, y = trial
    a = pair.add @ blank.ravel()
    b = y.ravel()
    p = sum(abs(a+b)**2)/2
    q = sum(abs(a-b)**2)/2
    if abs(p+q-1) > 1e-10:
        raise ValueError("Not all source signs are accounted for")
    return float(p/(p+q))


def pulses(modes, y):
    """The uniform tip and odd outcomes on the emitted arm, including its spectator."""
    a, b = [m.T @ y for m in modes]
    return np.array([np.linalg.norm(a-b)**2/2, np.linalg.norm(b)**2])


def delays(device, y):
    """Compare one occupied arm with storage. The other arm has no measured outcome."""
    v = source.rotate(device) @ y
    other = device.book.occupied[:, :2].sum(axis=1) != 1
    if np.linalg.norm(v[other]) > 1e-10:
        raise ValueError("More than one uniform input or a missing output")
    h = exposure(device, 0, 0).toarray()
    e, u = np.linalg.eigh(h)
    weight = (abs(u.T @ v)**2).sum(axis=1)
    # Mix integer holds on fresh copies. Include the high line in every draw.
    j = np.arange(DELAYS+1)
    t = np.add.outer(OFFSETS, j)
    z = np.exp(-1j*t[..., None]*e) @ weight
    p = .5+.5*(z[..., None]*return_clock.SETTINGS).real
    return np.einsum("ijk,j->ik", p, binom.pmf(j, DELAYS, .5))


def work(clicks, eps, cal):
    a, b = clicks/plan.TRIALS
    lo, hi = cal["gain"]
    x, y = cal["unit"]
    return (2*lo*(a-eps)+9*x*(b-eps), 2*hi*(a+eps)+9*y*(b+eps))


def read(k, signal, arms, cal, eps, n):
    """Independent extra pair price after deducting contact and switch work."""
    p = ranges(k/plan.TRIALS, eps)
    s = ranges(2*signal/plan.TRIALS-1, 2*eps)
    gain = ranges(cal["idle"]["value"][1], cal["idle"]["radius"][1])
    cost = ratio((min(x*y for x in s for y in gain), max(x*y for x in s for y in gain)), p)
    a, b = cal["unit"]
    return n*a-cost[1]-sum(r[1] for r in arms), n*b-cost[0]-sum(r[0] for r in arms)


def measure(pair, rng, cal, load, even, eps):
    x, y = pair.launch(load, even=even)
    counts = rng.multinomial(plan.TRIALS, source.outcomes(pair, (x, y)))
    mark = rng.binomial(plan.TRIALS, signs(pair, (x, y)))
    y = y/np.linalg.norm(y)
    arms = []
    for modes, arm, z in zip(pair.modes, pair.arms, (y, y.T), strict=True):
        clicks = rng.binomial(plan.TRIALS, pulses(modes, z))
        waits = rng.binomial(plan.TRIALS, delays(arm[1], z))
        price = return_clock.line(waits, plan.TRIALS, eps+1e-7)
        bill = work(clicks, eps, cal)
        arms.append(dict(meters=clicks.tolist(), work=bill, counts=waits.tolist(), rest=price,
                         flight=plan.flight(price, bill, cal)))
    pair_price = read(plan.TRIALS-int(counts[0]), mark, [a["work"] for a in arms], cal, eps, load)
    return dict(load=load, even=even, counts=counts.tolist(), sign=mark, arms=arms, fee=pair_price)


def sample():
    cal = plan.calibrate()
    targets = plan.forecast(cal)
    pair = source.Pair()
    rng = np.random.default_rng(plan.SEED)
    count = len(plan.LOADS)*len(SHIFTS)*(6+1+2*(2+4*len(OFFSETS)))
    eps = sqrt(log(2*count/.01)/(2*plan.TRIALS))+1e-8
    rows = [measure(pair, rng, cal, n, fee, eps) for fee in SHIFTS for n in plan.LOADS]
    for r in rows:
        t, = [v for v in targets if v["load"] == r["load"]]
        diff = abs(np.array(r["counts"])/plan.TRIALS-np.r_[t["outcomes"], 0.])
        r["difference"] = float(max(diff))
        r["matched"] = bool(max(diff) <= eps+t["tolerance"])
    return dict(trials=plan.TRIALS, seed=plan.SEED, calibration=cal, targets=targets,
                count=count, error=eps, rows=rows)
