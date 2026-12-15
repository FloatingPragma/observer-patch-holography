"""Rotate the even input to the near contact and count the unfiltered far excess."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from . import balance, plan, source


def propagate(device, t):
    return expm(-1j*t*device.generator(0).toarray()) @ source.rotate(device)


def terminal(pair, trial, t, side):
    data = []
    for k, x in enumerate(trial):
        a, b = [propagate(arm[k], t) for arm in pair.arms]
        y = a @ (x/np.linalg.norm(x)) @ b.T
        p = (abs(y)**2).sum(axis=1-side)
        device = pair.arms[side][k]
        count = device.book.occupied[:, 4:6].sum(axis=1)
        # From the far home toward its neighbour. The conjugate guide reverses all fields.
        flux = (2*side-1)*device.spine[-1].fields
        if np.max(abs(flux)) > 6:
            raise ValueError("Unresolved field")
        data.append((np.bincount(count, weights=p, minlength=3),
                     np.bincount(flux+6, weights=p, minlength=13)))
    return data


def difference(rng, p, weights, eps):
    k = np.array([rng.multinomial(plan.TRIALS, z/sum(z)) for z in p])
    y = float((k[1]-k[0]) @ weights/plan.TRIALS)
    return k.tolist(), balance.ranges(y, float(np.ptp(weights)*eps))


def sample(account):
    rng = np.random.default_rng(plan.FLIGHT_SEED)
    pair = source.Pair()
    count = 2*2*len(account["rows"])*len(plan.STOPS)
    eps = sqrt(log(2*count/.01)/plan.TRIALS)+1e-8
    rows = []
    for r in account["rows"]:
        trial = pair.launch(r["load"], even=r["even"])
        for side, arm in enumerate(r["arms"]):
            for expected in arm["flight"]["rows"]:
                t = expected["tick"]
                detector, field = zip(*terminal(pair, trial, t, side))
                clicks, interval = difference(rng, detector, np.arange(3), eps)
                link, outward = difference(rng, field, np.arange(-6, 7), eps)
                a, b = expected["far"]
                matched = a <= interval[1] and b >= interval[0]
                rows.append(dict(load=r["load"], even=r["even"], side=side, tick=t,
                                 occupied=clicks, field=link, far=interval, flux=outward,
                                 per_lower=balance.ratio(outward, interval),
                                 predicted=expected, passed=bool(matched)))
    return dict(seed=plan.FLIGHT_SEED, count=count, error=eps, trials=plan.TRIALS, rows=rows)
