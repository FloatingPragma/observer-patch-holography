"""Reopen the middle link and compare outcomes on the 924-word physical guide."""

from math import log, pi, sqrt

import numpy as np
from scipy.stats import binom

from ..open_guide import return_clock as clock
from . import closed_plan as plan
from .closed import Closed

DELAY = 96


def rates(c, times, hands=(1, 1), *, shift=0., copy=False):
    x, y = [c.evolve(v, j, times, shift) for j, v in enumerate(c.inputs(hands))]
    c.fork(x, hands, inverse=True)
    c.fork(y, hands, inverse=True)
    c.rotate(x, 4, pi/4)
    c.rotate(y, 4, pi/4)
    read = c.book.occupied[:, 6] == 1
    x, y = x[:, read], y[:, read]
    if copy:
        p = (abs(x)**2+abs(y)**2).sum(axis=1)/2
        return np.repeat(p[:, None], 4, axis=1)
    return np.stack([np.sum(abs(x+s*y)**2, axis=1)/2 for s in clock.SETTINGS], axis=1)


def delayed(c, **settings):
    waits = np.add.outer(clock.OFFSETS, np.arange(DELAY+1))
    records = rates(c, waits.ravel(), **settings).reshape(len(waits), DELAY+1, 4)
    p = binom.pmf(np.arange(DELAY+1), DELAY, .5)
    return np.einsum("ijk,j->ik", records, p)


def signed(p):
    return p[:, ::2]-p[:, 1::2]


def sample(expected, *, shift=0., seed=plan.TEST_SEED):
    rng = np.random.default_rng(seed)
    n = plan.TRIALS
    count = 4*len(expected)*(len(clock.OFFSETS)+len(plan.HANDS)*len(plan.STOPS))
    error = sqrt(log(2*count/.01)/(2*n))+1e-7
    rows = []
    for trial, fields in enumerate(plan.SETTINGS):
        c = Closed(*fields)
        target = expected[trial]
        if target["trial"] != trial:
            raise ValueError("Unmatched preparation")
        table = {(s["hands"], s["tick"]): s for s in target["stops"]}
        agreed = 0
        residual = 0.
        observed = []
        for h in plan.HANDS:
            p = rates(c, plan.STOPS, h, shift=shift)
            k = rng.binomial(n, np.clip(p, 0., 1.))
            for t, actual, sample_signal in zip(plan.STOPS, signed(p), signed(k/n), strict=True):
                test = table[h, t]
                deviation = max(abs(actual-test["signal"]))
                residual = max(residual, float(deviation))
                agreed += int(max(abs(sample_signal-test["signal"])) <= test["limit"]+2*error)
            observed.append(k.tolist())
        donor = rng.binomial(n, delayed(c, shift=shift))
        line = clock.line(donor, n, error)
        lo, hi = target["total"]
        rows.append(dict(trial=trial, hits=observed, passed=agreed, residual=residual,
                         signs=donor.tolist(), price=line, matched=bool(lo <= line[1] and hi >= line[0])))
    return dict(seed=seed, trials=n, count=count, error=error, rows=rows)
