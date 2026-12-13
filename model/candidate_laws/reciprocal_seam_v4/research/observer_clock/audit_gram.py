"""Exhaust the two-count class and connected-triple comparison on both layouts.

From RER run
    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.audit_gram

Fresh preparations with zero exterior. Hold the initial companion fixed.
Each accepted final word contributes once, even if several partitions pass.
"""

from collections import defaultdict
from functools import cache
from itertools import combinations, product
import json
from math import pi
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix

from ..repair_geometry.geometry import BASE

Q = (0, 1, 1, 1, 0, -3)
TOL = 2e-12


@cache
def gate(before, after):
    """Stay and swap amplitudes including the active link's full electric phase."""
    g = pi / 4
    h = np.array([[g + before**2 / 108, -g], [-g, g + after**2 / 108]])
    return expm(-1j * h)[:, 0]


def splits(graph):
    for leg in graph:
        nine = graph.copy()
        nine.remove_node(leg)
        if not nx.is_connected(nine):
            continue
        for cuts in combinations(nine.edges, 2):
            partition = nine.copy()
            partition.remove_edges_from(cuts)
            triples = list(nx.connected_components(partition))
            if all(len(t) == 3 for t in triples):
                yield leg, triples


def evolve(row, sides, initial):
    def flux(w, k):
        return sum(Q[w[j]] for j in sides[k])

    live = {initial: 1 + 0j}
    for active in row["layers"][:2]:
        idle = set(range(len(sides))) - set(active)
        live = {
            w: z * np.exp(-1j * sum(flux(w, k) ** 2 for k in idle) / 108)
            for w, z in live.items()
        }
        for k in active:
            i, j = row["edges"][k]
            out = defaultdict(complex)
            for w, z in live.items():
                moved = list(w)
                moved[i], moved[j] = moved[j], moved[i]
                swapped = tuple(moved)
                stay, send = gate(flux(w, k), flux(swapped, k))
                out[w] += stay * z
                out[swapped] += send * z
            live = out
    assert abs(sum(abs(z) ** 2 for z in live.values()) - 1) < TOL
    return live


def audit(row, companion, expected):
    graph = nx.Graph(row["edges"])
    assert nx.is_tree(graph) and row["strict"] == [[0, 9], [3, 6]]
    sides = []
    for a, b in row["edges"]:
        cut = graph.copy()
        cut.remove_edge(a, b)
        sides.append(nx.node_connected_component(cut, a))
    options = list(splits(graph))
    assert all(leg == 9 or {0, 1, 9} in triples for leg, triples in options)

    def accepted(w):
        return any(
            w[leg] == companion and all(sum(w[i] >= 4 for i in t) == 1 for t in triples)
            for leg, triples in options
        )

    rows, cols, values = [], [], []
    final_ids = {}
    colours = product((1, 2, 3), repeat=6)
    for n, (weak, c) in enumerate(product((4, 5), colours)):
        initial = (
            9 - companion,
            c[0],
            c[1],
            9 - weak,
            c[2],
            c[3],
            weak,
            c[4],
            c[5],
            companion,
        )
        for w, z in evolve(row, sides, initial).items():
            if accepted(w):
                rows.append(final_ids.setdefault(w, len(final_ids)))
                cols.append(n)
                values.append(z)

    size = 2 * 3**6
    accepted_map = coo_matrix(
        (values, (rows, cols)), shape=(len(final_ids), size)
    ).tocsr()
    gram = accepted_map.conj().T @ accepted_map
    diagonal = gram.diagonal()
    np.testing.assert_allclose(diagonal, np.repeat(expected, 3**6), rtol=0, atol=TOL)
    # Maximum column sum bounds the off-diagonal contribution for every
    # normalized coherent input because the residual is Hermitian.
    gram.setdiag(0)
    bound = float(abs(gram).sum(axis=0).max())
    assert bound < TOL and diagonal.real.max() + bound < 0.377
    return size, bound


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    source = json.loads(BASE.read_bytes())
    record = json.loads(Path(__file__).with_name("early.json").read_bytes())
    assert source["manifest_sha256"] == record["manifest"]
    assert len(source["layouts"]) == 2 and record["site_six_charges"] == [0, -3]
    expected = record["original_class_and_groups"]
    counts, errors = zip(
        *(audit(row, peer, expected) for row in source["layouts"] for peer in (4, 5))
    )
    print(
        f"{sum(counts)} columns across four comparisons, "
        f"diagonal {min(expected):.12f} to {max(expected):.12f}, "
        f"maximum off-diagonal column sum {max(errors):.3g}"
    )


if __name__ == "__main__":
    main()
