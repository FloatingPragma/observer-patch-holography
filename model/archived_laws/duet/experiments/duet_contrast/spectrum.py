"""Check both local-clock observation kernels on every two-half placement."""

from itertools import combinations_with_replacement
from math import exp
import json

import numpy as np

from . import weigh


def kernel(gate, amplitude=1.0):
    # Q only contains jumps. The observable kernels below are sampled at
    # actual load and face ticks, which cannot also be payments.
    sites = range(20)
    states = list(combinations_with_replacement(sites, 2))
    n = len(states)
    indices = {pair: k for k, pair in enumerate(states)}
    neighbours = [np.flatnonzero(row).tolist() for row in weigh.layout()[1]]
    jump = np.zeros((n, n))
    weights = np.ones(n)
    rates = np.array([[weigh.rate(i, 6 + k, amplitude) for k in range(3)] for i in sites])
    receipt = 1 - rates if gate else rates
    for a, pair in enumerate(states):
        for i in set(pair):
            count = pair.count(i)
            for k in range(1, count + 1):
                weights[a] *= receipt[i, k - 1] / rates[i, k]
            for j in neighbours[i]:
                changed = list(pair)
                changed.remove(i)
                other = tuple(sorted([*changed, j]))
                jump[a, indices[other]] = rates[i, count] * receipt[j, pair.count(j)] / 600
    weights /= weights.sum()
    jump -= np.diag(jump.sum(axis=1))
    flow = weights[:, None] * jump
    np.testing.assert_allclose(flow, flow.T, atol=2e-18, rtol=0)
    # Test every possible starting site against the independent first-move formula.
    for h in sites:
        row = jump[indices[h, h]]
        pred = weigh.prediction(h, amplitude, gate)
        measured = [row[indices[tuple(sorted([h, j]))]] for j in neighbours[h]]
        np.testing.assert_allclose(measured / np.sum(measured), pred["probabilities"], atol=1e-14)
        assert abs(11 / 80 * rates[h, 2] / sum(measured) - pred["mean_ticks"]) < 1e-9
    checks = {}
    for site, kind, fraction in ((0, "face", 1 / 16), (13, "load", 0.065)):
        d = np.array([fraction * rates[site, x.count(site)] for x in states])
        clock = np.linalg.solve(np.diag(d) - jump, np.diag(d))
        assert clock.min() >= -1e-14
        np.testing.assert_allclose(clock.sum(axis=1), 1.0, atol=1e-13, rtol=0)
        root = np.sqrt(weights * d)
        symmetric = root[:, None] * clock / root
        np.testing.assert_allclose(symmetric, symmetric.T, rtol=0, atol=2e-14)
        values = np.linalg.eigvalsh(symmetric)
        assert values[0] > 0 and values[-2] < 1 - 1e-10 and abs(values[-1] - 1) < 2e-13
        checks[kind] = (float(values[0]), float(values[-2]))
    shares = np.array(
        [sum(w * x.count(i) / 2 for x, w in zip(states, weights, strict=True)) for i in sites]
    )
    return dict(extremes=checks, near=float(shares[0]), far=float(shares[13]))


if __name__ == "__main__":
    print(json.dumps([kernel(gate) for gate in range(2)], indent=2))
