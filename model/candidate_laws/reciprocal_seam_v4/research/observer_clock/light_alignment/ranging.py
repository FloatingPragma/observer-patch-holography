"""Round trips on the actual contacts whose currents enter the work test."""

import json
from itertools import permutations

import numpy as np
from scipy.linalg import expm

from . import reference as r, transfer as t

THRESHOLD = .00025


def ping(guide, home, relay, symmetric=False):
    """Launch a lower on the first appointment facing the relay."""
    if home == relay:
        raise ValueError("Expected two different holders")
    i, j = guide.ix[home], guide.ix[relay]
    start = (home-int(home > relay)) % 2
    moves = [expm(-1j*guide.generator(n)) for n in (0, 1)]

    def step(state, count):
        n = (start+count) % 2
        if symmetric:
            return r.port(guide, n, state)[0]
        u = moves[n]
        return u @ state @ u.conj().T

    state = np.zeros((10, 10), complex)
    state[i, i] = 1.
    arrivals = []
    for count in range(3):
        state = step(state, count)
        arrivals.append(float(state[j, j].real))
    # Separate copies for the scan and the reply.
    distance = next(n for n, p in enumerate(arrivals, 1) if p > THRESHOLD)
    # Count the joint event. A miss or a rejected flag contributes zero.
    # A successful relay measurement retains its compatible electric writes.
    state = np.zeros_like(state)
    state[j, j] = arrivals[distance-1]
    returns = []
    for count in range(distance, distance+6):
        state = step(state, count)
        returns.append(float(state[i, i].real))
    return dict(home=t.waves.PATH[home], relay=t.waves.PATH[relay], start=start,
                symmetric=symmetric, arrivals=arrivals, returns=returns)


def fronts(row, threshold=THRESHOLD):
    def first(values):
        return next(n for n, p in enumerate(values, 1) if p > threshold)

    a = first(row["arrivals"])
    b = first(row["returns"])
    return a, a+b


def run():
    links = t.waves.wiring(False)
    cases = []
    for f, gain in r.FIELDS:
        guide = t.build(links, f, gain)
        records = [ping(guide, i, j, symmetric)
                   for i, j in permutations(range(3, 7), 2)
                   for symmetric in (False, True)]
        cases.append(dict(field=f, gain=gain, records=records))
    return dict(manifest_sha256=t.waves.step.PIN, holders=t.waves.PATH, cases=cases)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
