"""Calibrate work on the angular contact using replicas of the original direct one."""

from math import hypot, log, sqrt

import numpy as np
from scipy.optimize import linear_sum_assignment

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..pair_guide import balance, plan, source
from . import ports, release

SEED = 1289
TRIALS = 2**34


def matchings(a):
    """Split the regular adjacency into complete home-to-tip pulse settings."""
    rest = a.copy()
    for _ in range(5):
        row, col = linear_sum_assignment(rest == 0)
        if np.any(rest[row, col] == 0):
            raise ValueError("A complete matching is missing")
        u = np.zeros_like(rest)
        u[row, col] = rest[row, col]
        rest[row, col] = 0.
        yield u
    if np.any(rest):
        raise ValueError("Incomplete partition")


def levels(u):
    i = np.eye(len(u))
    return np.block([[RATE*i, -RATE*u.conj().T], [-RATE*u, (RATE+9/PHASE_DENOMINATOR)*i]])


def meter(old, new, x, phase=1):
    """Resolve the two prices with all twelvefold degeneracies left coherent."""
    energy, p = np.linalg.eigh(old)
    after, q = np.linalg.eigh(new)
    if max(abs(energy-after)) > 1e-10:
        raise ValueError("The direct price calibration cannot transfer")
    n = len(old)//2
    projections = [u @ (u.conj().T @ x) for u in (p[:, :n], p[:, n:])]
    low, high = projections
    v = [low, high+phase*low, phase*high]
    return np.array([[np.linalg.norm(u.conj().T @ y)**2/2 for y in v]
                     for u in (q[:, :n], q[:, n:])])


def scales(cal):
    return [hypot(2*g, 9*z) for g, z in zip(cal["gain"], cal["unit"], strict=True)]


def infer(k, cal, direct):
    gap = scales(cal)
    # Two calibrated work scores per side and source setting.
    radius = sqrt(log(2*12/.01)/(2*TRIALS))
    value = 2*(k[1, 1]-k[:, 2].sum())/TRIALS
    lo = min(g*(value-4*radius) for g in gap)-1e-8
    hi = max(g*(value+4*radius) for g in gap)+1e-8
    gain = cal["gain"]
    a, b = balance.ratio((lo, hi), (gain[0]*direct[0], gain[1]*direct[1]))
    c = 1-b, 1-a
    if not 0 <= c[0] <= c[1] <= 1:
        raise ValueError("Unresolved angular factor")
    m = [g+4.5*z-hypot(g*w, 4.5*z) for g, z, w in
         zip(gain, cal["unit"], reversed(c), strict=True)]
    # Initial high on the first old replica has probability 1/2.
    loss = .5+float(k[1].sum()-k.sum(axis=0) @ np.arange(3))/TRIALS
    raw = [g*v for g in gap for v in (loss-3*radius, loss+3*radius)]
    return dict(signed=(lo, hi), visibility=c, price=m, loss=(min(raw)-1e-8, max(raw)+1e-8))


def sample(target):
    pair = source.Pair()
    rng = np.random.default_rng(SEED)
    cal = plan.calibrate()
    old = levels(np.eye(12))
    rows = []
    for r in target["rows"]:
        a, p = ports.prepare(r["side"])
        z = release.launch(pair, r["load"], r["side"])[1]
        x = np.kron(z, release.channel(p)[:, None])
        # Each setting is an alternative full-strength comparison on fresh copies.
        choices = [levels(u) for u in matchings(a)]
        rates = sum(meter(old, h, x) for h in choices)/5
        wrong = sum(meter(old, h, x, -1) for h in choices)/5
        k = rng.multinomial(TRIALS, rates.ravel()).reshape(2, 3)
        rows.append(dict(load=r["load"], side=r["side"], counts=k.tolist(),
                         shifted=wrong.tolist(), **infer(k, cal, r["direct"])))
    return dict(seed=SEED, trials=TRIALS, rows=rows)
