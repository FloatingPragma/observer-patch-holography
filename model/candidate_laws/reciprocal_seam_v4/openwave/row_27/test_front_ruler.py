"""Independent path sums, direction, sensitivity and two source checks."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import atan, comb, degrees, sqrt

import networkx as nx
import numpy as np

from . import front_ruler as m
from ...runner import check

REC = json.loads(m.OUT.read_bytes())


def test_replay():
    check(m.run(), REC)
    assert REC["proper_radius"] is REC["lapse"] is None


def test_paths_independent_of_localization():
    chart, _, _, _ = m.sphere_input.build(False)
    graph = nx.Graph()
    # Count seam multiplicity explicitly, including the changed crossing
    # where one of the two shortest paths has an area-two intermediate.
    for i, j in combinations(range(len(chart.curl)), 2):
        k = len(set(chart.curl[i]).intersection(chart.curl[j]))
        if k:
            graph.add_edge(i, j, weight=k)

    def check_echo(i, j, n, response):
        assert n == 2 * nx.shortest_path_length(graph, i, j)
        value = 0
        for path in nx.all_shortest_paths(graph, i, j):
            x = F(1)
            for a, b in zip(path[:-1], path[1:], strict=True):
                x *= F(graph[a][b]["weight"], 3)
                if b != j:
                    x /= 3 * chart.areas[b]
            value += x
        assert abs(response - float(value**2)) < 1e-12

    assert {(i, j) for i, j, *_ in REC["held"]} == set(permutations(m.SITES, 2))
    for row in REC["held"]:
        check_echo(*row)
    for j, _, _, _, _, n, response in REC["hub"]:
        check_echo(237, j, n, response)
    assert graph[252][256]["weight"] == 1
    graph.remove_edge(252, 256)
    check_echo(252, 256, *REC["changed_crossing"])
    assert REC["changed_crossing"][0] == 4


def test_angles_and_distances_without_arrival_counts():
    addresses = {}
    eps = 2e-7
    table = []
    for d in range(1, 5):
        for i in range(d + 1):
            scale = F(comb(d, i), 3 * 81 ** (d - 1))
            table.append([scale * comb(d - 1, k) for k in (d - i, i)])
    assert min(
        max(abs(x[0] - y[0]), abs(x[1] - y[1])) for x, y in combinations(table, 2)
    ) > F(6, 10**7)
    for j, a, b, u, v, n, flux in REC["hub"]:
        assert max(a, b) > m.LIMIT + eps and flux > m.LIMIT + eps
        for e in product((-eps, eps), repeat=2):
            assert m.locate(np.array([a, b]) + e) == [u, v]
        addresses[j] = [u, v]
    assert addresses[252] == [2, 1] and addresses[256] == [1, 2]
    for j, a, b, n, flux in REC["reverse"]:
        assert n == 6 and abs(flux - 1 / 6561) < 1e-12
        assert m.locate(np.array([a, b])) == addresses[j]
    assert m.predict(addresses[252], addresses[256])[0] == 2
    assert abs(degrees(atan(sqrt(3) / 5)) - 19.106605) < 0.000001
    assert abs(degrees(atan(sqrt(3) / 9)) - 10.893395) < 0.000001
    # Unit edges in the tangent continuation, even its fastest group delay
    # cannot return within this observed bin.
    assert 2 * sqrt(6 * 7) > 12 > 6
    assert 2 * sqrt(12) < 7 < 8


def test_hidden_source_and_mirror_work():
    # At the first layer p drives two opposing dipoles. The local dipole
    # feeds back through two equal degree-six vertices sharing one edge.
    # L has Ld=7d there. Ld also has three ±1 outgoing sites per side.
    # Thus d^T Ld = 14 and d^T L²d = 104. The remote dipole has
    # d^T L²r = 2 by path subtraction, d^T L²e_252 = 1.
    local = F(6, 3) - F(4 * 14, 27) + F(104, 243)
    assert local == F(86, 243)
    for row, s in zip(REC["same_opposite_excess_on_off"], (1, -1), strict=True):
        disabled = local + s * F(2, 243)
        enabled = disabled + s * F(1, 81)
        np.testing.assert_allclose(
            row, [float(enabled**2), float(disabled**2)], atol=1e-12, rtol=0
        )
