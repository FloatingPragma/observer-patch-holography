"""Grouped observations with independent sender settings and location clocks."""

import numpy as np

from .... import records, replay
from ....passage import route
from .. import clocks
from . import echo, read


def sample(rng, trial, turns, k, **options):
    p = echo.questions(trial, turns, k, **options)
    return rng.binomial(read.N, np.round(p, 12)).tolist()


def signals(rng, trip, mark):
    original = trip.prepare(mark)
    normal = tuple(echo.operators(original))
    altered = tuple(echo.operators(original, active_only=True))
    d = len(trip.path)-1
    banks = dict(scan=[sample(rng, trip, normal, i) for i in range(1, 7)],
                 copied=sample(rng, trip, normal, d, copied=True),
                 absorbed=sample(rng, trip, normal, d, absorb=True),
                 active=sample(rng, trip, altered, d))
    changes = []
    for n in range(2, d+1):
        shifted = trip.prepare(mark, n)
        moved = tuple(echo.operators(shifted))
        active = tuple(echo.operators(shifted, active_only=True))
        changes.append(dict(links=[echo.field_pair(s, trip, n, mark) for s in (original, shifted)],
                            sign=sample(rng, trip, moved, d),
                            absorbed=sample(rng, trip, moved, d, absorb=True),
                            active=sample(rng, trip, active, d)))
    return dict(**banks, changes=changes)


def experiment():
    rng = np.random.default_rng(9071404)
    runs = []
    # Each registration uses two independent clock preparations on the deposited fields.
    rates = {(k, m): clocks.rates(k, m, True, collider=True) for k in (2, 3) for m in (0, 5)}

    def panel(k, t):
        results = []
        for m in (0, 5):
            p = np.round(rates[k, m][t], 12)
            results.append(rng.multinomial(clocks.COPIES, p/p.sum()).tolist())
        return results

    for trip in echo.routes():
        timers = [[panel(trip.k, out), panel(trip.k, back)] for out, back in trip.events()]
        runs.append(dict(k=trip.k, sender=trip.sender, mirror=trip.mirror, clocks=timers,
                         banks=[signals(rng, trip, mark) for mark in (5, 1, 4)]))
    return dict(collider=replay.VERSION, manifest=route.lens.stream.PIN, trials=read.N,
                clocks=clocks.COPIES, runs=runs)


if __name__ == "__main__":
    records.save("dimer/exchange/echo/counts.json", experiment())
