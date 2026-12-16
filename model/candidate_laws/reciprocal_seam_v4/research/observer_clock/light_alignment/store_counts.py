"""Finite simulated frequencies for the moving prediction and reserved stop."""

import json
from itertools import product
from math import log, sqrt

import numpy as np

from . import reference as ref, supplier as bank, transfer as t

TRIALS = 2**30
SEED = 2026121504
ERROR = .001
# Two fields, two independent receivers, two moving launches with
# 4 configurations x (two cut, two energy) plus three reference rates,
# and the final eight stationary energy rates.
FREQUENCIES = 2*2*(2*(4*4+3)+8)
EPS = sqrt(log(2*FREQUENCIES/ERROR)/(2*TRIALS))


def experiment(guide, j, rng):
    counts = []
    gap = float(np.diff(guide.meter()[0])[0])

    def sample(p):
        hit = int(rng.binomial(TRIALS, p))
        counts.append(hit)
        return hit/TRIALS

    def readings(k):
        rows = {}
        for a, b in product((1, 5), repeat=2):
            x = a == 5
            y = b == 5
            charge = (4/3 if x else -1/3)*(4/3 if y else -1/3)
            store = (4/3 if x else -1/3)*(16/9 if y else -7/9)
            plus, minus = [bank.paid(guide, k, sign, a, b) for sign in (1, -1)]
            i = t.HOMES[j]
            data = [store*sample(r["stores"][i, 1]) for r in (plus, minus)]
            if k:
                data.extend(charge*sample(p) for p in plus["cuts"][j, :, 1])
            rows[a, b] = data
        hi, lo, *cut = np.sum(list(rows.values()), axis=0).tolist()
        return dict(gap=gap, positive=hi, negative=lo, cut=cut)

    intervals = []
    for k in (.04, .125):
        row = readings(k)
        pulse = ref.probe(guide, k)
        pulse["success"] = sample(pulse["success"])
        pulse["cuts"][j] = list(map(sample, pulse["cuts"][j]))
        intervals.append(ref.uncertainty(row, pulse, j, EPS))
    fit = ref.fit(*intervals)
    stop = readings(0.)
    # The gap is fixed by the apparatus. Include the same conservative
    # allowance EPS for its calibration as in the two moving estimates.
    delta = EPS*115/27
    lo = 5*(gap-EPS)*(stop["positive"]-delta)
    hi = 5*(gap+EPS)*(stop["positive"]+delta)
    contrast = stop["positive"]-stop["negative"]
    stopped_contrast = [2.5*(gap-EPS)*(contrast-2*delta),
                        2.5*(gap+EPS)*(contrast+2*delta)]
    return dict(pair=t.waves.PATH[4+2*j:6+2*j], counts=counts, fitted=fit,
                stopped_contrast=stopped_contrast,
                moving=[ref.bounds(x["estimate"]) for x in intervals],
                stopped=[lo, hi])


def run():
    rng = np.random.default_rng(SEED)
    links = t.waves.wiring(False)
    cases = [dict(field=f, **experiment(t.build(links, f), j, rng))
             for f in (-1, 0) for j in (0, 1)]
    return dict(seed=SEED, trials=TRIALS, frequencies=FREQUENCIES,
                error=ERROR, epsilon=EPS, cases=cases)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
