"""Independent full-word products and the one-marker reduction."""

from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import invariant


def test_headon():
    data = invariant.read()
    check(data, json.loads(Path(invariant.__file__).with_suffix(".json").read_bytes()))
    assert data["long_guide"]["parity"] == 0
    for r in data["trials"]:
        q, bulk, raw = np.array(r["registered"]).T
        assert np.ptp(q) < 2e-12
        assert np.ptp(bulk) > 0.009 and np.ptp(raw) > 0.73
        if r["direction"] == "inward":
            assert np.ptp(np.array(r["free"])[:, 0]) > 0.39


def aligned_price(n):
    # Full binary tensor space. Construct the previous triple operators
    # directly, with one bare exchange sign on each exposed end.
    names = list(product(range(2), repeat=n))
    unit = np.eye(len(names), dtype=complex)
    edges = range(n - 1)
    swaps = [
        unit[[names.index(w[:j] + w[j : j + 2][::-1] + w[j + 2 :]) for w in names]]
        for j in edges
    ]
    gates = [(unit + 1j * s) / (1 + 1j) for s in swaps]
    q = 2 * unit - swaps[0] - swaps[-1]
    for j, (a, b) in enumerate(zip(swaps, swaps[1:])):
        q += (3 * unit - a - b - a @ b @ a + (-1) ** j * 1j * (a @ b - b @ a)) / 2
    one = np.array([i for i, w in enumerate(names) if sum(w) == 1])
    return unit, gates, q, one


def test_all_small_priorities():
    for n in range(2, 7):
        unit, gates, q, one = aligned_price(n)

        def circuit(seq):
            op = unit
            for j in seq:
                op = gates[j] @ op
            return op

        both = [circuit([*range(p, n - 1, 2), *range(1 - p, n - 1, 2)]) for p in (0, 1)]
        for priority in permutations(range(n - 1)):
            u = circuit(sorted(range(n - 1), key=priority.__getitem__))
            layers, p = invariant.align(priority)
            d = circuit([j for layer in layers for j in layer])
            np.testing.assert_array_equal(d @ u, both[p] @ d)
            price = d.conj().T @ (q.conj() if p else q) @ d
            np.testing.assert_array_equal(u.conj().T @ price @ u, price)
            poly = 2 * unit - (1 - 1j) * u - (1 + 1j) * u.conj().T
            np.testing.assert_array_equal((poly - price)[np.ix_(one, one)], 0)
            if n >= 4:
                # The full sweep polynomial loses additivity.
                assert np.linalg.norm(poly - price) > 1
