"""Independent bounds and route and direct-range comparisons on the matched homes."""

import json
from math import cos, pi, sin, sqrt

import networkx as nx
import numpy as np
import pytest

from . import parallax as p


def test_replay():
    data = p.receipt()
    assert json.loads((p.HERE / "receipts.json").read_text()) == data
    assert data["paired_counts"] == [4] * 6 + [6, 6] + [4] * 4
    assert [r["visits"] for r in data["from_756"]][::2] == [6, 4, 4, 4, 6]
    assert [r["path"][1] for r in data["from_756"]] == [776] * 9


def test_independent_lower():
    # Any detour using the unknown exterior must leave at an open stub and re-enter.
    g, coords, paths = p.graph()
    data = json.loads((p.s.HERE / "sites.json").read_text())
    unknown = {
        r[0] - p.OFFSET
        for r in data["rows"]
        if any(
            k - p.OFFSET not in g and order for k, order in p.s.lens.links(r).items()
        )
    }
    close = nx.multi_source_dijkstra_path_length(g, unknown)
    for (i, j), path in paths.items():
        bound = max(abs(x - y) for x, y in zip(coords[i], coords[j], strict=True))
        assert len(path) - 1 == nx.shortest_path_length(g, i, j)
        assert max(bound, close[i] + close[j] + 2) >= len(path) - 1
    # The inner length-six count has redundant independent paths.
    assert len(list(nx.all_shortest_paths(g, p.P[6], p.Q[6]))) == 3


@pytest.mark.parametrize("k,w", [(0, 0.4), (0.04, 0.1), (0.11, 0.5), (1 / 6, 0.93)])
def test_direct_control(k, w):
    g, coords, _ = p.graph()

    def point(x):
        a, b = (i - 1.5 for i in coords[x])
        if k == 0:
            return np.array([sqrt(1 - w) * a, sqrt(w) * b])
        return np.array(
            [
                sqrt(1 - w) * cos(k * a),
                sqrt(1 - w) * sin(k * a),
                sqrt(w) * cos(k * b),
                sqrt(w) * sin(k * b),
            ]
        )

    def dist(x, y):
        if k == 0:
            return np.linalg.norm(point(x) - point(y))
        return np.arccos(np.dot(point(x), point(y))) / k

    for x, y in g.edges:
        assert abs(dist(x, y) - 1) < 1e-11
    v = [dist(p.Q[4], p.P[i]) for i in range(3, 10)]
    k0, w0 = p.fit(v[1], v[5])
    assert abs(k - k0) < 1e-10 and abs(w - w0) < 1e-10
    assert abs(v[3] - 2) < 1e-12
    for i in (3, 5, 7, 9):
        assert abs(p.distance(k0, w0, 4 - i, 8 - i) - v[i - 3]) < 1e-11
    assert abs(cos(k * v[1]) + cos(k * v[5]) - 2 * cos(2 * k) * cos(k * v[3])) < 1e-14
    assert 11 * k < pi


def test_finite_tolerance():
    # Sign of the median deficit with independent ±.005 errors on all lengths.
    g, coords, _ = p.graph()
    for k, w in [(1 / 6, 0.5), (1 / 8, 1 / 3)]:
        _, a, _, b, _, c, _ = p.control(g, coords, k, w)["Q4_to_P3_through_P9"]
        e = 0.005
        assert (a + e) ** 2 + (c + e) ** 2 < 2 * ((b - e) ** 2 + (2 - e) ** 2)
    assert p.fit(4, 4) is None
    assert p.fit(3, 3) is None
