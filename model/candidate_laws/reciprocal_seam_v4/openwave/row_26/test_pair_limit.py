"""Independently replay the displayed mixtures with the dense v4 release."""

from itertools import combinations
import json

import numpy as np

from . import pair_limit as p


def test_two_homes_always_have_a_blind_contrast():
    report = json.loads(p.OUT.read_bytes())
    assert report == p.report()
    key, homes = p.s.v.find(p.GROUP)
    assert key == ([[0, 1], [2, 3], [4, 5], [1, 4], [2, 4]], "CBADAD", [1, 2, 3, 0, 4])
    assert homes.tolist() == report["homes"]
    _, s, gates, lower, basis = p.s.apparatus(key, -1)
    assert s.layers == ((0, 1), (2,), (3, 4))
    assert s.edges == ((2, 3), (4, 5), (1, 4), (0, 1), (2, 4))
    assert [s.words[i] for i in basis[:, 1:].real.argmax(axis=0)] == [
        (5, 0, 5, 4, 5, 4),
        (5, 4, 5, 0, 5, 4),
        (5, 4, 5, 4, 5, 0),
    ]
    x = np.asarray(p.PROBES).T
    np.testing.assert_array_equal(np.sum((x.conj() * x).real, axis=0), [2, 2, 2, 4, 3])
    v = basis[:, 1:] @ (x / np.linalg.norm(x, axis=0))
    scores = np.zeros(5)
    for layer, gate in zip(s.layers, gates, strict=True):
        for edge in layer:
            scores += np.pi / 4 * (1 - np.sum(v.conj() * v[s.swaps[edge]], axis=0).real)
        v = gate @ v
    for gate in gates:
        v = gate @ v
    for a, b in combinations(range(6), 2):
        row = report["comparisons"][f"{a}{b}"]
        c = np.array(row["contrast"])
        plus, minus = np.maximum(c, 0), np.maximum(-c, 0)
        assert abs(sum(plus) - 1) < 1e-12 and abs(sum(minus) - 1) < 1e-12
        codes = (lower[:, a] + 2 * lower[:, b]).astype(int)
        table = np.eye(4)[codes].T @ abs(v) ** 2
        np.testing.assert_allclose(table @ plus, table @ minus, rtol=0, atol=1e-12)
        assert abs(abs(scores @ c) - row["gap"]) < 2e-12
        assert row["gap"] > 0.06719
