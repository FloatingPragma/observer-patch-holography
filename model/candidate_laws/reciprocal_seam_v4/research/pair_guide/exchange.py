"""Interfere two preparations, leaving both partners and the filled seats in place."""

from math import log, sqrt

import numpy as np

from ..open_guide.spin_plan import inputs
from . import orientation, plan, source


def separate(device, x):
    """Retain the full remote output. Index the two local spectator stocks explicitly."""
    u = source.rotate(device) @ x
    b = device.book
    ids = b.words[b.words % 4 == 1]
    result = np.stack([u[b.labels[ids]], u[b.labels[ids+1]]]).reshape(2, -1)
    if abs(np.linalg.norm(result)-1) > 1e-10:
        raise ValueError("Missing or repeated local stock")
    return result


def compare(x, *, graded=True):
    """Swap two two-seat blocks by four adjacent transpositions."""
    stay = np.einsum("ia,jb->ijab", x, x)
    move = np.zeros_like(stay)
    for i, j in np.ndindex(2, 2):
        bits = [1-i, i, 1-j, j]
        sign = 1
        for k in (1, 0, 2, 1):
            if graded and bits[k] == bits[k+1] == 1:
                sign = -sign
            bits[k], bits[k+1] = bits[k+1], bits[k]
        move[bits[1], bits[3]] = sign*stay[i, j]
    return np.vdot(stay, move)


def sample(targets):
    a, b, prep = inputs()
    pair = source.Pair()
    rng = np.random.default_rng(orientation.TEST_SEED)
    count = len(targets["rows"])*len(b)
    bound = sqrt(log(2*count/.01)/(2*plan.TRIALS))+1e-8
    rows = []
    for r in targets["rows"]:
        side = r["side"]
        _, y = pair.launch(r["load"])
        u = separate(pair.arms[side][1], (y.T if side else y)/np.linalg.norm(y))
        # Charts travel with the two swapped stocks. The two remote factors stay put.
        chart = np.array([np.vdot(np.outer(a, v), np.outer(v, a)) for v in b])
        if side:
            chart = chart.conjugate()
        rates = .5+.5*(compare(u)*chart).real
        k = rng.binomial(plan.TRIALS, np.clip(rates, 0., 1.))
        x = k/plan.TRIALS
        lo, hi = np.array(r["predictions"]).T
        ok = (lo <= x+bound) & (hi >= x-bound)
        j = prep["unit"]
        rows.append(dict(load=r["load"], side=side, counts=k.tolist(), passed=int(sum(ok)),
                         aligned=float(x[j]), unsigned=float(.5+.5*compare(u, graded=False).real),
                         turn=float(x[prep["turn"]])))
    return dict(seed=orientation.TEST_SEED, trials=plan.TRIALS, count=count, error=bound, rows=rows)
