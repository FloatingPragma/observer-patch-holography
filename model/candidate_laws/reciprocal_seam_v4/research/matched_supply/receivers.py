"""Direct occupied-word propagation and sampled terminal observations."""

from math import log, sqrt

import numpy as np
from scipy.stats import binom

from ..open_guide import return_clock as clock
from . import forecast
from .machine import Machine


class Run:
    def __init__(self, device, mask):
        self.book = b = device.book
        self.energy, self.basis = np.linalg.eigh(device.generator(mask).toarray())
        label = sum(3 << (2*i) for i in range(1, b.contacts, 2))+b.added
        self.input = self.basis[b.labels[label]]

    def propagate(self, times):
        phases = np.exp(-1j*np.outer(times, self.energy))
        return (phases*self.input) @ self.basis.T

    def rates(self, times):
        y = self.propagate(times)
        if max(abs(np.linalg.norm(y, axis=1)-1)) > 1e-10:
            raise ValueError("Incomplete word bank")
        return np.clip(abs(y)**2 @ self.book.occupied, 0., 1.)


def storage(a, b, *, copy_rail=False):
    """Match the two donor branches on exactly the same charged words after return."""
    t = np.add.outer(clock.OFFSETS, np.arange(clock.DELAYS+1)).ravel()
    free = a.book.occupied[:, 0] == 0
    x = a.propagate(t)
    y = b.propagate(t)[:, b.book.labels[a.book.words[free]+1]]
    both = (abs(x[:, ~free])**2).sum(axis=1)/2
    x = x[:, free]
    baseline = both+(abs(x)**2+abs(y)**2).sum(axis=1)/4
    signal = np.sum(x.conj()*y, axis=1)/2
    if copy_rail:
        signal *= 0.
    bias = (signal[:, None]*clock.SETTINGS).real
    rates = (baseline[:, None]+bias).reshape(len(clock.OFFSETS), -1, 4)
    weights = binom.pmf(np.arange(clock.DELAYS+1), clock.DELAYS, .5)
    return np.einsum("ijk,j->ik", rates, weights)


def sample(plan):
    rng = np.random.default_rng(forecast.SEED)
    donor = np.random.default_rng(forecast.CLOCK_SEED)
    trials = forecast.TRIALS
    lookup = {(r["field"], r["mask"], r["tick"]): r for r in plan["rows"]}
    error = sqrt(log(2*len(plan["clocks"])*len(clock.OFFSETS)*4/.01)/(2*trials))+1e-6
    logs, clocks = [], []
    for f in forecast.FIELDS:
        devices = [Machine(forecast.N, k, f) for k in (0, 1)]
        for mask in forecast.MASKS:
            a, b = [Run(d, mask) for d in devices]
            counts = []
            agreed = 0
            discrepancy = 0.
            for name, run in (("blank", a), ("loaded", b)):
                for t, p in zip(forecast.TICKS, run.rates(forecast.TICKS), strict=True):
                    prediction = lookup[f, mask, t]
                    limit = prediction["limit"]
                    k = rng.binomial(trials, p)
                    delta = float(max(abs(p-prediction[name])))
                    if delta > limit:
                        raise ValueError("Forecast misses a stock probability")
                    discrepancy = max(discrepancy, delta)
                    agreed += int(sum(abs(k/trials-prediction[name]) <= limit+plan["error"]))
                    counts.append(k.tolist())
            logs.append(dict(field=f, mask=mask, hits=counts, agreed=agreed, residual=discrepancy))
            if mask in forecast.GROUPS:
                hits = donor.binomial(trials, storage(a, b))
                price = clock.line(hits, trials, error)
                clocks.append(dict(field=f, mask=mask, hits=hits.tolist(), price=price))
    return dict(trials=trials, seed=forecast.SEED, rows=logs, clock_seed=forecast.CLOCK_SEED,
                error=error, clocks=clocks)
