"""Check the dimensional obstruction without feeding link ranges to the reader."""

from itertools import combinations, permutations

import networkx as nx
import numpy as np
import pytest
from flint import arb, arb_mat

from .. import leaves
from . import strength


@pytest.mark.parametrize("level,minimum", [(1, 6), (2, 5), (3, 7), (4, 4)])
@pytest.mark.parametrize("tag", [1, 5])
@pytest.mark.parametrize("field", [True, False])
def test_frequency_witness(level, minimum, tag, field):
    result = strength.production(level, tag, field)
    assert result["minimum"] >= minimum > 3
    assert len(result["witness"]) >= result["negative"]+1


def dimension(delta):
    gram = (delta[0, :, None]+delta[None, 0, :]-delta)/2
    eigen = np.linalg.eigvalsh(gram)
    assert min(eigen) > -1e-10
    return np.count_nonzero(eigen > 1e-10)


@pytest.mark.parametrize("dim", [2, 3])
def test_independent_targets(dim):
    sites, exact, counts = strength.targets(dim)
    measured = strength.infer(counts)
    assert measured["minimum"] == dim
    gains = {p: np.sqrt(x*exact[p[::-1]]) for p, x in exact.items()}
    for pivot in range(len(sites)):
        delta = strength.invert(gains, pivot)
        x = np.delete(sites-sites[pivot], pivot, axis=0)
        x = x/(x*x).sum(axis=1)[:, None]
        after = ((x[:, None]-x[None, :])**2).sum(axis=2)
        assert np.allclose(delta, after*(.15+.01*pivot)*(.25-.015*pivot))
        assert dimension(delta) == dim


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_gain_inversion_on_exact_guide(level):
    graph = nx.Graph(list(leaves.guide(level)))
    names = sorted(i for i in graph if graph.degree(i) == 1)
    t = leaves.calibration(5)
    symmetric = {}
    for a, b in permutations(names, 2):
        path = nx.shortest_path(graph, a, b)
        forks = sum(graph.degree(v) == 3 for v in path)
        symmetric[a, b] = t**(len(path)-1)*(1-t)**(forks/2)
    for pivot in names:
        delta = strength.invert(symmetric, pivot)
        for i, j, k in combinations(range(len(delta)), 3):
            _, x, y = sorted([delta[i, j], delta[j, k], delta[k, i]])
            assert np.isclose(x, y, rtol=1e-12, atol=0)
        assert dimension(delta) == len(names)-2


def test_sign_boxes_and_missing_receiver():
    # The midpoint passes but one admissible off-diagonal spoils the witness.
    assert strength.positive(arb_mat([[1, .9], [.9, 1]]))
    assert not strength.certified([[arb(1), arb(.9, .2)], [arb(.9, .2), arb(1)]],
                                  (0, 1), np.eye(2), 1)
    _, _, rates = strength.targets(3)
    del rates[0, 1]
    with pytest.raises(ValueError, match="Missing"):
        strength.infer(rates)
    rates[0, 1] = 0.
    with pytest.raises(ValueError, match="Unresolved"):
        strength.infer(rates)
    # Two positive directions reject even arbitrarily many Euclidean coordinates.
    inconsistent = {(a, b): (.001 if a//2 == b//2 else .25)
                    for a, b in permutations(range(4), 2)}
    with pytest.raises(ValueError, match="No compatible"):
        strength.infer(inconsistent)
