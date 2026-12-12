"""Check all real single charges against the short isolated moves on the Level 1 source."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, permutations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_13.field_tags.isolation import (
    audit,
)

SOURCE = Path(audit.__file__).resolve().parents[1] / "result.json"
EDGES = ((32, 70), (17, 19))
TIPS = (33, 35, 14, 15, 29, 31)
# Coefficients of the three independent real readings c,u,v.
Q = np.array([(0, 0, 0)] + [(1, 0, 0)] * 3 + [(0, 1, 0), (0, 0, 1), (0, 1, 1)])


def source(g):
    """Use the actual ordered repair amplitudes, discarding all electric amounts."""
    x = [0] * 80
    for i in TIPS:
        x[i] = 1  # All colour names have the same charge.
    x[32] = x[17] = 6
    assert {(a, b) for a, b in g.edges if {x[a], x[b]} == {0, 6}} == set(EDGES)
    for i, j in product(range(7), repeat=2):
        col = electric.repair_terms(i, j)
        for t in col:
            assert np.array_equal(Q[i] + Q[j], Q[t.left] + Q[t.right])
        if {i, j} != {0, 6}:
            (t,) = col
            assert (t.left, t.right, t.flux, t.amplitude) == (i, j, 0, 1)
    words = electric.repair_terms(6, 0)
    assert {(t.left, t.right, t.collar, F(t.amplitude)) for t in words} == {
        (i, 9 - i, (coin, 2), F(1 if i == 4 else -1, 2))
        for i, coin in product((4, 5), (0, 1))
    }
    reports = {}
    multiplicities = Counter()
    for order in permutations(EDGES):
        for terms in product(words, repeat=2):
            stocks = x.copy()
            for (i, j), t in zip(order, terms, strict=True):
                assert (stocks[i], stocks[j]) == (6, 0)
                stocks[i], stocks[j] = t.left, t.right
            assert set(stocks) <= {0, 1, 4, 5}
            key = "".join("U" if stocks[i] == 4 else "L" for i in (32, 17))
            assert reports.setdefault(key, stocks) == stocks
            multiplicities[key] += 1
    assert len(multiplicities) == 4 and set(multiplicities.values()) == {8}
    return reports


def circles(g, edges):
    """Build an independent signed cycle basis and compare with the c2 boundaries."""
    basis = nx.cycle_basis(g)
    assert len(basis) == 26
    m = np.zeros((26, len(edges)), dtype=int)
    for k, row in enumerate(basis):
        for i, j in pairwise(row + [row[0]]):
            m[k, edges.index((min(i, j), max(i, j)))] = 1 if i < j else -1
    return m


def supports(g, edges, D, C, cycles):
    """All connected supports touching the active sites, with at most three edges."""
    level = {frozenset((i,)) for i in audit.ALL}
    for width in (1, 2, 3):
        level = {s | {j} for s in level for i in s for j in g[i] if j not in s}
        for sites in sorted(map(sorted, level)):
            tree = g.subgraph(sites)
            assert nx.is_tree(tree)
            ids = [k for k, (i, j) in enumerate(edges) if i in tree and j in tree]
            assert len(ids) == width
            # Removing one row of tree divergence gives a unimodular matrix.
            small = sp.Matrix(D[np.ix_(sites[:-1], ids)].tolist())
            assert abs(small.det()) == 1
            inverse = np.array(small.inv().tolist(), dtype=int)
            assert np.array_equal(inverse @ D[np.ix_(sites[:-1], ids)], np.eye(width))
            local = cycles[:, ids] @ inverse
            faces = C[ids].T @ inverse
            # Each gives exactly the same linear constraints for all local changes.
            assert (
                sp.Matrix(local).rref()[0][:width, :]
                == sp.Matrix(faces).rref()[0][:width, :]
            )
            yield width, sites, local


@cache
def forced(rows):
    """Which single readings vanish identically on this simultaneous kernel?"""
    matrix = sp.Matrix(rows) if rows else sp.zeros(0, 3)
    kernel = matrix.nullspace()
    return "".join(
        name for i, name in enumerate("cuv") if all(w[i] == 0 for w in kernel)
    )


def moves(family, stocks):
    count, occupancy, axes, at_zero, at_one = (Counter() for _ in range(5))
    for w, sites, local in family:
        original = np.array([stocks[j] for j in sites])
        for p in permutations(range(len(sites))):
            count[w] += 1
            output = original[list(p)]
            if np.array_equal(original == 0, output == 0):
                continue
            occupancy[w] += 1
            delta = Q[output] - Q[original]
            assert not delta.sum(axis=0).any()
            coefficients = local @ delta[:-1]
            assert sp.Matrix(coefficients).rank() == sp.Matrix(delta).rank()
            rows = tuple(sorted({tuple(map(int, r)) for r in coefficients if r.any()}))
            axes_forced = forced(rows)
            assert axes_forced
            axes[axes_forced] += 1
            # The six colour tips can be checked without assigning c.
            if np.array_equal(original == 1, output == 1):
                assert "u" in axes_forced or "v" in axes_forced
            for table, bank in [([1, 0, -3], at_zero), ([1, -3, 0], at_one)]:
                if not (coefficients @ table).any():
                    assert not (delta @ table).any()
                    bank[w] += 1
            assert (coefficients @ [4, -3, -9]).any()
    assert sum(count.values()) == 2078 and sum(occupancy.values()) == 1106
    return dict(
        permutations=count,
        occupancy_changes=occupancy,
        vanishing=axes,
        admitted_at_u_zero=at_zero,
        admitted_at_v_zero=at_one,
    )


def disjoint(edges, cycles, stocks, lower):
    """Compare the whole and quarter writers on the earlier matching test."""
    values = (0, 4, 4, 4, -12 - lower, lower)
    charges = [values[i] for i in stocks]
    assert sum(charges) == 0
    # Pair totals determine unordered numerical charges.
    distinct = sorted(set(values))
    assert (
        len({a + b for a in distinct for b in distinct})
        == len(distinct) * (len(distinct) + 1) // 2
    )
    options = [
        (i, j, (charges[j] - charges[i]) * cycles[:, k])
        for k, (i, j) in enumerate(edges)
        if charges[i] != charges[j]
    ]
    survivors = []

    def visit(start, used, word, curl):
        n = 0
        for k in range(start, len(options)):
            i, j, flow = options[k]
            if i in used or j in used:
                continue
            nxt = word + [(i, j)]
            total = curl + flow
            if not total.any():
                survivors.append(nxt)
            n += 1 + visit(k + 1, used | {i, j}, nxt, total)
        return n

    count = visit(0, set(), [], 0)
    assert count == 584 and survivors == [[(17, 19)]]
    return dict(
        matchings=count,
        circulation_zero=survivors,
        bridge_work=str(F(charges[17] ** 2 - charges[19] ** 2, 18 * 16)),
    )


def booked(g, stocks):
    """Distinguish one net operation from separately powered swaps."""
    path = [32, 35, 34] if stocks[32] == 4 else [70, 32, 35, 34]
    H = g.copy()
    H.remove_edges_from(pairwise(path))
    assert nx.is_connected(H) and stocks[34] == 0
    steps = list(pairwise(path))
    word = steps + steps[-2::-1]
    results = []
    for quarter in [False, True]:
        values = [0, 1, 1, 1, F(-3, 4), F(-9, 4)] if quarter else electric.CHARGE_THIRDS
        active = stocks.copy()
        field = Counter()
        impulses = []
        for i, j in word:
            assert g.has_edge(i, j)
            amt = values[active[j]] - values[active[i]]
            if not quarter:
                t = electric.swap_term(active[i], active[j])
                assert (t.left, t.right, t.flux) == (active[j], active[i], amt)
            impulses.append(str(amt))
            field[i, j] += amt
            active[i], active[j] = active[j], active[i]
        assert active[34] == 4 and active[path[0]] == 0
        assert all(active[i] == stocks[i] for i in g if i not in (34, path[0]))
        net = [field[e] for e in steps]
        assert any(field.values()) == quarter
        assert any(F(v) for v in impulses)
        results.append(dict(booked_impulses=impulses, net=list(map(str, net))))
    return dict(path=path, whole=results[0], quarter=results[1])


def run(mounted=False):
    t, c, _, d, strict, sha = audit.acquire.chart(1, mounted)
    prior = json.loads(SOURCE.read_bytes())
    assert (
        prior["manifest_sha256"] == audit.acquire.PINS[0]
        and sha == prior["archive_sha256"]
    )
    assert prior["services"] == list(map(list, EDGES))
    assert set(audit.TIPS) == set(TIPS) and audit.ALL == set(TIPS + (17, 19, 32, 70))
    edges = t.seams
    g = nx.Graph(edges)
    assert len(g) == 80 and len(edges) == 105 and nx.is_connected(g)
    assert set(g[19]) == {17}
    # A strict opening cannot itself serve as the hypothesized isolated move.
    assert sorted(strict) == [(1, 3), (10, 11), (25, 66)]
    for removed in (strict, [(32, 70)]):
        h = g.copy()
        h.remove_edges_from(removed)
        assert nx.is_connected(h)
    cycles = circles(g, edges)
    D, C = d.toarray().astype(int), c.toarray().astype(int)
    assert not (D @ cycles.T).any()
    family = list(supports(g, edges, D, C, cycles))
    data = {}
    for key, stocks in source(g).items():
        data[key] = dict(
            connected=moves(family, stocks),
            booked=booked(g, stocks),
            whole=disjoint(edges, cycles, stocks, -12),
            quarter=disjoint(edges, cycles, stocks, -9),
        )
    return dict(
        release=prior["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=sha,
        services=prior["services"],
        supports=Counter(w for w, _, _ in family),
        patterns=data,
    )


if __name__ == "__main__":
    print(json.dumps(run("--archive" in sys.argv), indent=2))
