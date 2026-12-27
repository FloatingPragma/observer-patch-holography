"""Audit the spectral lower bound independently of a choice of spin coordinates."""

from itertools import combinations, product

import networkx as nx
import numpy as np
import pytest

from . import support


@pytest.mark.parametrize("level,size,required,sets", [(0, 20, 8, 375), (1, 80, 35, 6900)])
def test_chart(level, size, required, sets):
    links = support.edges(level)
    graph = nx.Graph(list(links))
    assert len(graph) == size and all(d == 3 for _, d in graph.degree)
    assert nx.diameter(graph) == (5 if not level else 11)
    assert not any(nx.triangles(graph).values())
    assert all(len(list(nx.common_neighbors(graph, i, j))) <= 1
               for i, j in combinations(graph, 2))
    assert support.disjoint_count(links) == sets == len(links)*(len(links)-1)//2-3*size

    pairs = support.forced_pairs(links)
    sites = [h for pair in pairs for h in pair]
    assert len(pairs)+1 == required
    assert len(set(sites)) == 2*len(pairs)
    # Different check from the construction. Any second perfect matching
    # would survive deletion of at least one of the proposed pairs.
    chosen = graph.subgraph(sites).copy()
    for a, b in pairs:
        chosen.remove_edge(a, b)
        matching = nx.max_weight_matching(chosen, maxcardinality=True)
        assert len(matching) == len(pairs)-1
        chosen.add_edge(a, b)


def test_matching_needed():
    # Two perfect matchings on a square can cancel even on commuting terms.
    square = {(0, 1), (1, 2), (2, 3), (0, 3)}
    with pytest.raises(ValueError, match="Alternative"):
        support.disjoint_count(square)
    assert len(support.forced_pairs(square)) == 1
    values = {a*b+b*c+c*d-d*a for a, b, c, d in product((-1, 1), repeat=4)}
    assert values == {-2, 2}


def test_polynomial_component():
    # A six-home path with noncommuting neighbours and lower-order clutter.
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    eye = np.eye(2, dtype=int)

    def word(operators):
        out = np.array([[1]])
        for i in range(6):
            out = np.kron(out, operators.get(i, eye))
        return out

    pairs = [word({i: x, i+1: z}) for i in range(5)]
    h = sum((i+1)*term for i, term in enumerate(pairs))+word({2: z})+2*word({})
    assert np.any(pairs[1] @ pairs[2] != pairs[2] @ pairs[1])
    unit = word({})
    shifted = (h-3*unit) @ (h+unit) @ (h-2*unit)
    top = pairs[0] @ pairs[2] @ pairs[4]
    assert np.trace(shifted @ top) == 64*6*1*3*5
    assert np.trace((h @ h) @ top) == 0
