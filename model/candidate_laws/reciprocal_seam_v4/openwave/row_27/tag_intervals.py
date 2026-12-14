"""Two forward signals, recording both outcomes on one continuing path."""

import json
from pathlib import Path

import numpy as np

from .return_time import short_return
from ..row_26 import patch_charge as c
from ..consensus import volume_response as v

OUT = Path(__file__).with_suffix(".json")
DATES = (63, 64, 65, 66, 128)


def propagate(rho, gates, start, stop):
    for t in range(start, stop):
        g = gates[t % 2]
        rho = g @ rho @ g.conj().T
    return rho


def first(pair, gates, tag):
    # Keep both subnormalized branches. Y is chosen independently later.
    hit, miss, untested = np.zeros((3, 27, 27), complex)
    for x in v.settings():
        rho = propagate(np.kron(x if tag else v.MIXED, pair), gates, 0, 3) / 12
        p = np.kron(c.a.PAIR, x)
        q = c.a.IDENTITY - p
        hit += p @ rho @ p
        miss += q @ rho @ q
        untested += rho
    return hit, miss, untested


def second(rho, gates, n):
    # Replace only 0. Retain the reduced pair after all previous operations.
    pair = c.a.pair(propagate(rho, gates, 3, n), 0)
    rates = short_return(pair, gates) if n % 2 else v.detect(pair, 0, gates)
    return rates


def experiment(rho, gates):
    pair = c.a.pair(rho, 0)
    initial = v.detect(pair, 0, gates)
    arms = [first(pair, gates, t) for t in (False, True)]
    rows = []
    for n in DATES:
        both = []
        for hit, miss, untested in arms:
            h, m, u = [second(branch, gates, n) for branch in (hit, miss, untested)]
            totals = h + m
            both.append(
                dict(
                    hit_and_match=h[-1].tolist(),
                    miss_and_match=m[-1].tolist(),
                    second_match=totals.tolist(),
                    without_first_read=u[-1].tolist(),
                )
            )
        rows.append(
            dict(
                send=n, read=n + len(totals) - 1, after_blank=both[0], after_tag=both[1]
            )
        )
    return dict(first_match=initial.tolist(), second=rows)


def run():
    gates = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    result = {}
    for name, weights in [("reference", c.prepare()[1]), ("uniform", c.RANKS / 26)]:
        rho = sum(w * b for w, b in zip(weights, branches, strict=True))
        result[name] = experiment(rho, gates)
    return dict(source=c.a.check_chart(), trials=result, proper_clock_ratio=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
