"""Recheck the complete neighbourhoods, scalar products and failure controls."""

from math import gcd
import json
from itertools import product

import pytest
from sympy import Matrix

from . import reweight as w

SAVED = json.loads((w.read.HERE / "weights.json").read_bytes())


def test_replay():
    assert w.record() == SAVED
    assert [p["t"] for p in SAVED["veto"]] == [*range(20), 22]
    assert [p["t"] for p in SAVED["fits"]] == [20, 21]


def test_rows_and_signs():
    _, cols, counts, depth, src, _, _, g = w.read.geometry()
    veto = {p["t"]: p for p in SAVED["veto"]}
    fits = {p["t"]: p for p in SAVED["fits"]}
    # Rebuild adjacency from shared rims, not the weight or orientation.
    across = {}
    for i, col in enumerate(cols):
        for side in col:
            across.setdefault(side, set()).add(i)
    adj = [
        set().union(*(across[side] for side in col)) - {i} for i, col in enumerate(cols)
    ]
    for t, _, y in w.read.traces(g, counts, src):
        if t in veto:
            p = veto[t]
            i, j = p["centre"], p["plane"]
            assert sorted(adj[i]) == p["neighbors"]
            assert all(t + depth[k] <= 23 for k in adj[i] | {i})
            dets = [int(Matrix([y[i], y[j], y[k]]).det()) for k in sorted(adj[i])]
            assert [(d > 0) - (d < 0) for d in dets] == p["signs"]
            assert any(dets) and min(dets) * max(dets) == 0
        elif t in fits:
            valid = {i for i, d in enumerate(depth) if d + t <= 23}
            sites = {i: sorted(adj[i]) for i in sorted(valid) if adj[i] <= valid}
            assert fits[t]["complete_centres"] == list(sites)
            weights = w.positive_weights(y, sites, w.BASIS[t])
            assert min(weights.values()) > 0 and gcd(*weights.values()) == 1
            for i, adjacent in sites.items():
                total = sum(
                    (weights[tuple(sorted((i, j)))] * Matrix(y[j]) for j in adjacent),
                    Matrix.zeros(3, 1),
                )
                assert Matrix(y[i]).cross(total).is_zero_matrix
            weights[0, 3] += 1
            with pytest.raises(AssertionError):
                w.check_laplacian(y, sites, weights)


def test_octahedron_and_folded_star():
    # A complete octahedron gives the three unit coordinate functions.
    rows = [
        tuple(s * int(k == j) for k in range(3)) for j, s in product(range(3), (1, -1))
    ]
    sites = {i: [j for j in range(6) if i // 2 != j // 2] for i in range(6)}
    weights = {(i, j): 1 for i in sites for j in sites[i] if i < j}
    w.check_laplacian(rows, sites, weights)
    assert all(
        w.obstruction(rows, i, adjacent) is None for i, adjacent in sites.items()
    )
    rows[5] = rows[4]
    assert w.obstruction(rows, 0, sites[0])
    with pytest.raises(AssertionError):
        w.check_laplacian(rows, sites, weights)
