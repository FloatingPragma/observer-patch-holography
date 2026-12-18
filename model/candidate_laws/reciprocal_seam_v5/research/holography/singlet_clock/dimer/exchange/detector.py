"""Fresh grouped draws on the two fixed junctions. Keep every rejection."""

from dataclasses import asdict

import numpy as np
from scipy.stats import beta

from ... import records, replay
from ...passage import route
from . import junction, release

TRIALS = {2: 2**18, 3: 2**34}
ALLOWANCE = 1e-11
# Target and survival for each of five instruments in four preparations.
TAIL = .01/(2*40)


def interval(hits, n):
    lo = beta.ppf(TAIL, hits, n-hits+1) if hits else 0
    hi = beta.isf(TAIL, hits+1, n-hits) if hits < n else 1
    return max(0., lo-ALLOWANCE), min(1., hi+ALLOWANCE)


def experiment():
    rng = np.random.default_rng(69230171)
    runs = []
    for k, n in TRIALS.items():
        stop, terminal = release.STOPS[k]
        for field in (True, False):
            counts = {}
            for name, (hit, survive) in release.comparison(k, field).items():
                p, q = round(hit, 14), round(survive, 14)
                counts[name] = rng.multinomial(n, [p, q-p, 1-q]).tolist()
            runs.append(dict(junction=asdict(junction.selection(k)), deposited=field,
                             stop=stop, terminal=terminal, copies=n, counts=counts))
    return dict(manifest=route.lens.stream.PIN, collider=replay.VERSION, runs=runs)


def compatible(counts, n, predictions):
    """Compare a bank of final replies to each fixed prediction without reading a path."""
    hit, other, failed = counts
    assert min(counts) >= 0 and hit+other+failed == n
    a, b = interval(hit, n)
    c, d = interval(hit+other, n)
    return [name for name, (p, q) in predictions.items() if a <= p <= b and c <= q <= d]


if __name__ == "__main__":
    data = experiment()
    records.save("dimer/exchange/records.json", data)
    for row in data["runs"]:
        length, trials = row["junction"]["length"], row["copies"]
        rates = release.comparison(length, row["deposited"])
        print(length, row["deposited"])
        for apparatus, replies in row["counts"].items():
            print(apparatus, replies, interval(replies[0], trials), compatible(replies, trials, rates))
