"""Check the signed-sector argument against spin matrices and the native graphs."""

from itertools import combinations, product
from math import atanh, prod, sqrt

from flint import arb, ctx
import networkx as nx
import numpy as np
import pytest

from . import trivalent


H = atanh(1/sqrt(5))


def pfaffian_terms(remaining, links):
    """Pair the first index. Each intervening index costs one exchange."""
    if not remaining:
        yield 1, ()
        return
    i, *others = remaining
    for pos, j in enumerate(others):
        if (i, j) in links:
            for c, pairs in pfaffian_terms(others[:pos]+others[pos+1:], links):
                yield (-1)**pos*c, ((i, j),)+pairs


def sector_scores(graph, h):
    # Independent numerical audit. Keep the two spin orientations separate.
    # Enumerate chord signs after vertex switches fix a spanning tree.
    count = len(graph)
    n = count//2
    links = sorted(tuple(sorted(e)) for e in graph.edges)
    tree = {tuple(sorted(e)) for e in nx.bfs_edges(graph, 0)}
    free = sorted(set(links)-tree)
    matchings = list(pfaffian_terms(list(range(count)), set(links)))
    order = [x for e in links for x in e]
    inversions = sum(a > b for a, b in combinations(order, 2))
    weight = np.zeros(2)
    derivative = np.zeros(2)
    for bits in product((-1, 1), repeat=len(free)):
        signs = dict.fromkeys(tree, 1)
        signs.update(zip(free, bits))
        skew = np.zeros((count, count))
        for (i, j), sign in signs.items():
            skew[i, j], skew[j, i] = sign, -sign
        rates = np.linalg.eigvalsh(1j*skew)[n:]
        pf = sum(c*prod(signs[e] for e in pairs) for c, pairs in matchings)
        assert np.isclose(rates.prod(), abs(pf), atol=1e-10, rtol=1e-11)
        # Use products of sinh instead of dividing by a possible zero rate.
        ch, sh = np.cosh(h*rates), np.sinh(h*rates)
        even, odd = ch.prod(), sh.prod()
        d_even = even * (rates @ np.tanh(h*rates))
        d_odd = sum(r*ch[k]*sh[:k].prod()*sh[k+1:].prod()
                    for k, r in enumerate(rates))
        parity = np.array([1, -1]) * (-1)**inversions * prod(bits) * np.sign(pf)
        weight += even + parity*odd
        derivative += d_even + parity*d_odd
    return weight/(2**len(free)), derivative/(len(links)*weight)


def direct_scores(graph, h):
    axes = (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
            np.diag([1, -1]))
    links = sorted(tuple(sorted(e)) for e in graph.edges)
    used = [0]*len(graph)
    terms = []
    for edge in links:
        term = np.array([[1]])
        for i in range(len(graph)):
            term = np.kron(term, axes[used[i]] if i in edge else np.eye(2))
            used[i] += i in edge
        terms.append(term)
    rows = []
    for orientation in (1, -1):
        spectrum = np.linalg.eigvalsh(orientation*terms[0]+sum(terms[1:]))
        w = np.exp(h*spectrum)
        rows.append((w.mean(), spectrum @ w / (len(links)*w.sum())))
    return np.array(rows).T


@pytest.mark.parametrize("graph", [nx.complete_graph(4), nx.complete_bipartite_graph(3, 3),
                                   nx.circular_ladder_graph(4)])
def test_projection_against_full_spin_trace(graph):
    # Even graphs with four-cycles obey the trace identity.
    np.testing.assert_allclose(sector_scores(graph, .71), direct_scores(graph, .71),
                               atol=2e-12, rtol=2e-12)


@pytest.mark.parametrize("level,low,high,weaker", [
    (0, ".33857342", ".33857343", ".47"),
    (1, ".35406751", ".35406752", ".44"),
])
def test_native_score(level, low, high, weaker):
    chart = nx.Graph(list(trivalent.edges(level)))
    bound = trivalent.score_bound(chart)
    with ctx.workprec(160):
        assert arb(low) < bound < arb(high)
        assert 3 * trivalent.score_bound(chart, weaker) > 1
    if not level:
        _, scores = sector_scores(chart, H)
        assert min(scores) > float(bound)


def test_scope_and_controls():
    with pytest.raises(ValueError, match="Four-cycle"):
        trivalent.score_bound(nx.cubical_graph())
    for bad in (nx.path_graph(5), nx.disjoint_union(nx.petersen_graph(), nx.petersen_graph())):
        with pytest.raises(ValueError, match="trivalent"):
            trivalent.score_bound(bad)
    with pytest.raises(ValueError, match="strength"):
        trivalent.score_bound(nx.petersen_graph(), 0)
    # A weak reference passes this necessary test, even on the full small chart.
    _, weak = sector_scores(nx.Graph(list(trivalent.edges(0))), .25)
    assert max(weak) < 1/3
