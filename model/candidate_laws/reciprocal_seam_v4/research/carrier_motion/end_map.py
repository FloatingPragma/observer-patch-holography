"""Reconstruct the tree, its repeat and the angular geometry from its ends.

Only the five names, their clock comparisons and F,E,H's own signed
filter tables enter this fit. The reader never opens an interior row.
"""

import json
from itertools import combinations, pairwise, permutations, product
from math import sqrt

import networkx as nx
import numpy as np

from .registration import HERE, digest

INPUT = HERE / "end_visits.json"
ENDS = "AFEHI"
NAMES = "ABCDEFGHI"
# Candidate type of each end, up to permutation of the three pairs.
FAMILIES = ((3, 1, 10), (0, 2, 8))
C = 1 / sqrt(5)
GRAM = (1 + C) * np.eye(3) - C


def read():
    data = json.loads(INPUT.read_bytes())
    assert list(data["end_addresses"]) == list(ENDS)
    assert (
        data["registration_sha256"]
        == "6305cacd19869eea8399da421d5ce387669d031386eb502ca98a8db7465264ff"
    )
    return data


def tree(front):
    """Each point on a path is identified by all its leaf distances."""
    d = np.zeros((5, 5), int)
    for p, q in combinations(range(5), 2):
        i, j = ENDS[p], ENDS[q]
        d[p, q] = d[q, p] = front[i + j] + front[j + i] - 1
    vectors = set()
    for a, b in combinations(range(5), 2):
        twice = d[a] - d[b] + d[a, b]
        if np.any(twice % 2):
            raise ValueError("Incompatible tree parity")
        meet = twice // 2
        side = d[a] - meet
        if np.any(side < 0) or np.any(meet < 0) or np.any(meet > d[a, b]):
            raise ValueError("Incompatible branch lengths")
        for n in range(d[a, b] + 1):
            vectors.add(tuple(side + abs(n - meet)))
    v = nx.Graph()
    v.add_nodes_from(vectors)
    for i, j in combinations(sorted(vectors), 2):
        if max(abs(u - w) for u, w in zip(i, j, strict=True)) == 1:
            v.add_edge(i, j)
    leaves = dict(zip(map(tuple, d), ENDS, strict=True))
    if not nx.is_tree(v) or {i for i in v if v.degree(i) == 1} != set(leaves):
        raise ValueError("Not a complete leaf metric")
    for k in v:
        if tuple(nx.shortest_path_length(v, k, j) for j in leaves) != k:
            raise ValueError("Unresolved point")
    # Give descriptive names only after the paths are known.
    interiors = {"AF": "B", "E": "D", "HI": "G", "": "C"}
    labels = leaves.copy()
    for x in v:
        if x in leaves:
            continue
        near = "".join(sorted(leaves[p] for p in v[x] if p in leaves))
        if near not in interiors:
            raise ValueError("Outside the tested shape")
        labels[x] = interiors.pop(near)
    if interiors:
        raise ValueError("Missing junctions")
    return nx.relabel_nodes(v, labels), d


def link(a, b):
    return "".join(sorted((a, b)))


def transitions(g):
    return sorted(link(i, j) for i, j in g.edges)


def passes(g, front):
    # Each junction orders only its own incident contacts.
    edges = transitions(g)
    choices = [
        list(permutations(sorted(link(i, j) for j in g[i])))
        for i in sorted(g)
        if g.degree(i) > 1
    ]
    paths = {
        a + b: [link(i, j) for i, j in pairwise(nx.shortest_path(g, a, b))]
        for a, b in permutations(ENDS, 2)
    }
    results = []
    for orders in product(*choices):
        before = {(a, b) for seq in orders for a, b in combinations(seq, 2)}
        if any(
            1 + sum((y, x) in before for x, y in pairwise(path)) != front[key]
            for key, path in paths.items()
        ):
            continue
        graph = nx.DiGraph()
        graph.add_nodes_from(edges)
        graph.add_edges_from(before)
        if nx.is_directed_acyclic_graph(graph):
            results.append([sorted(s) for s in nx.topological_generations(graph)])
    return results


def learn_ports(cal):
    answers = {}
    for leaf, counts in cal["filters"].items():
        readings = np.asarray(counts)
        if (
            readings.shape != (12, 3)
            or cal["filter_attempts"] <= 0
            or np.any(readings < 0)
            or np.any(readings.sum(axis=1) != cal["filter_attempts"])
        ):
            raise ValueError("Incomplete filter counts")
        score = readings @ np.array([1, -1, 0]) / cal["filter_attempts"]
        p = int(np.argmax(score))
        if abs(score[p] - 1) > 0.005 or any(
            abs(abs(v) - C) > 0.005
            for v in score
            if v != score[p] and abs(v + 1) > 0.005
        ):
            raise ValueError("Port levels fail calibration")
        if sum(score > 0.95) != 1 or sum(score < -0.95) != 1:
            raise ValueError("Unresolved filter pair")
        answers[leaf] = p
    return answers


def colourings(g, filters):
    """Three distinct contact types around a trivalent site."""
    edges = transitions(g)
    family = {i: nx.shortest_path_length(g, "A", i) % 2 for i in g}
    options = []
    for home in (0, 1):
        if any(p not in FAMILIES[family[i] ^ home] for i, p in filters.items()):
            continue
        fixed = {
            link(i, next(iter(g[i]))): FAMILIES[family[i] ^ home].index(p)
            for i, p in filters.items()
        }
        free = [e for e in edges if e not in fixed]
        for seq in product(range(3), repeat=len(free)):
            table = {**fixed, **dict(zip(free, seq, strict=True))}
            if all(len({table[link(i, k)] for k in g[i]}) == g.degree(i) for i in g):
                options.append((home, table))
    return options


def integer_chart(g, labels):
    # Positive direction points out of A's half of the bipartition.
    x = {"C": np.zeros(3, dtype=int)}
    parity = nx.single_source_shortest_path_length(g, "A")
    for i, j in nx.bfs_edges(g, "C"):
        v = np.eye(3, dtype=int)[labels[link(i, j)]]
        x[j] = x[i] + (-1) ** parity[i] * v
    return np.array([x[i] for i in NAMES])


def build(cal):
    if any(
        len(row) != 6 or any(n < 0 or n > cal["attempts"] for n in row)
        for row in cal["direct"].values()
    ):
        raise ValueError("Invalid visit record")
    if set(cal["writes_between_visits"]) != set(ENDS):
        raise ValueError("Missing clock")
    front = {
        key: next((i + 1 for i, k in enumerate(row) if k), 0)
        for key, row in cal["direct"].items()
    }
    if set(front) != {a + b for a, b in permutations(ENDS, 2)} or not all(
        front.values()
    ):
        raise ValueError("Missing first arrival")
    g, d = tree(front)
    alternatives = passes(g, front)
    waits = set(cal["writes_between_visits"].values())
    if len(waits) != 1:
        raise ValueError("Inconsistent local waits")
    fixed = [r for r in alternatives if len(r) in waits]
    if len(fixed) != 1:
        raise ValueError("Ambiguous cut")
    filters = learn_ports(cal)
    layouts = colourings(g, filters)
    if len(layouts) != 1:
        raise ValueError("Ambiguous port assignment")
    home, labels = layouts[0]
    chart = integer_chart(g, labels)
    return {
        "first": front,
        "contact_counts": d.tolist(),
        "contacts": transitions(g),
        "possible_orders": alternatives,
        "layers": fixed[0],
        "reports": filters,
        "type_at_A": list(FAMILIES[home]),
        "edge_labels": labels,
        "integer_positions": chart.tolist(),
    }


def repeat(layers):
    u = np.eye(9, dtype=complex)
    for layer in layers:
        for i, j in layer:
            a, b = NAMES.index(i), NAMES.index(j)
            step = (1 + 1j) * (u[a] - u[b]) / 2
            u[a] -= step
            u[b] += step
    assert np.array_equal(u.conj().T @ u, np.eye(9))
    return u


def axes(positions, labels):
    """Orthonormal axes and origin from four common sightings."""
    idx = [NAMES.index(i) for i in labels]
    origin = positions[idx[0]]
    base = positions[idx[1:]] - origin
    rot = np.linalg.solve(np.linalg.cholesky(base @ base.T), base).T
    return (positions - origin) @ rot


def agreement(first, second):
    idx = [NAMES.index(i) for i in "AFEH"]
    x, y = first[idx], second[idx]
    rot = np.linalg.solve(x[1:] - x[0], y[1:] - y[0])
    shift = y[0] - x[0] @ rot
    assert np.linalg.norm(rot.T @ rot - np.eye(3)) < 1e-10
    return rot, shift


def run():
    data = read()
    answer = build(data["calibration"])
    return {
        "input_sha256": digest(INPUT),
        "manifest_sha256": data["manifest_sha256"],
        **answer,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
