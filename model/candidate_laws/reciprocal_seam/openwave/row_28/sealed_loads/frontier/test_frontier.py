from collections import Counter, defaultdict
from itertools import combinations, product
import json
from math import log
import networkx as nx
import pytest
from . import read as r


def test_registered_limits():
    a = r.record()
    assert a == json.loads((r.HERE / "record.json").read_text())
    assert a["sides"] == [1643, 0, 1633] and a["holes"] == 192
    assert a["areas"][3:7] == [2, 8, 30, 124]
    assert a["expected_fraction"] < 0.00299
    e = a["query_error_over"]
    assert (
        0.79628 - float(r.P) / 0.997 - e * log(2 / e) + (1 - e) * log(1 - e) > 0.00017
    )
    with pytest.raises(AssertionError):
        r.proof(500)


def children(key):
    # Independent forward refinement with explicit vertex coordinates.
    tri = [(65536, 0, 0), (0, 65536, 0), (0, 0, 65536)]
    for shift in reversed(range(16)):
        d = (key >> (2 * shift)) % 4
        mids = [
            tuple((a + b) // 2 for a, b in zip(x, y, strict=True))
            for x, y in zip(tri, tri[1:] + tri[:1], strict=True)
        ]
        tri = mids if d == 3 else [tri[d], mids[d], mids[d - 1]]
    return tri


def test_address_grid():
    _, center, c = r.context()
    for key in (
        center,
        1360085543,
        1591541982,
        0,
        4**16 - 1,
        1597151106,
        1597151119,
        1597151113,
    ):
        assert tuple(map(sum, zip(*children(key), strict=True))) == r.point(key)
    # Each same-orientation pair of moves advances one of six lattice directions.
    for m in range(1, 7):
        chart = nx.Graph()
        for x, y in product(range(-m - 2, m + 3), repeat=2):
            for i, j in ((x, y), (x + 1, y), (x, y + 1)):
                chart.add_edge((x, y, 1), (i, j, 0))
        dist = nx.single_source_shortest_path_length(chart, (0, 0, 0), cutoff=2 * m)
        assert len(dist) == 1 + 3 * m * (2 * m + 1)
        for i in range(m + 1):
            assert dist[i, -m, 0] == 2 * m and (i, -m - 1, 1) not in dist
    assert min(c) > 3 * 5056


def strip(w, h):
    seams = defaultdict(list)
    for i, j in product(range(w), range(-h, 0)):
        a, b, c, d = (i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)
        for face in ((a, b, c), (b, c, d)):
            for edge in combinations(face, 2):
                seams[tuple(sorted(edge))].append(face)
    links = {}
    for e, pair in seams.items():
        if len(pair) == 2:
            links[e] = pair
        elif e[0][1] == e[1][1] == 0:
            links[e] = ["top", pair[0]]
    return links


def test_every_two_by_two_strip():
    links = strip(2, 2)
    assert len(links) == 10
    outcomes = Counter()
    for mask in range(1 << len(links)):
        open_graph = nx.Graph()
        closed = nx.Graph()
        open_graph.add_node("top")
        for n, (edge, pair) in enumerate(links.items()):
            if mask >> n & 1:
                open_graph.add_edge(*pair)
            else:
                closed.add_edge(*edge)
        reaches = any(
            f != "top" and sum(y == -2 for _, y in f) == 2
            for f in nx.node_connected_component(open_graph, "top")
        )
        cut = any(
            {0, 2} <= {x for x, _ in component}
            for component in nx.connected_components(closed)
        )
        assert reaches != cut
        outcomes[reaches] += 1
    assert min(outcomes.values()) > 0


def test_no_backtrack_counts():
    # Closed non-reversing walks from the unrestricted adjacency recurrence.
    q = Counter({(0, 0): 1})
    old = Counter()
    for k, expected in enumerate(r.walks()[1:], 1):
        t = Counter()
        for (x, y), n in q.items():
            for i, j in r.steps:
                t[x + i, y + j] += n
        for xy, n in old.items():
            t[xy] -= (6 if k == 2 else 5) * n
        assert t[0, 0] == expected
        old, q = q, t
