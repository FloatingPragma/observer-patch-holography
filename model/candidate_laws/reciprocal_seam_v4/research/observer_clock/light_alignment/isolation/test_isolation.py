"""Check the inference on other networks and the survey on the original release."""

from fractions import Fraction
from itertools import combinations, permutations

import numpy as np
import pytest
from scipy.sparse import bmat, csc_matrix, eye, hstack
from scipy.sparse.linalg import splu

from ..joint_price import supplier
from ..pair_source import loops
from . import inverse, layers, survey


@pytest.fixture(scope="module")
def bank():
    return survey.prepare()


def test_debits_against_grounded_system_and_changed_sheet(bank):
    groups, _, records = bank
    sites, bare, thick, _ = layers.contrast(groups)
    index = {x: i for i, x in enumerate(sites)}
    thin, double = map(layers.pair_prices, (bare, thick))
    assert len(records) == 148
    assert len(records)*(1-.18**4)**survey.ATTEMPTS < 2e-28
    for (i, j), record in records.items():
        low, high = map(float, survey.debit(record))
        price = thin[index[i], index[j]]
        assert low <= price <= high
        assert double[index[i], index[j]] < low
        step, start, end = record
        np.testing.assert_allclose(supplier.debit((step, start), (step, end)), [low, high],
                                   atol=1e-16, rtol=0)
        kept, gate = supplier.switch([.2], [price], step*supplier.UNIT)
        assert list(kept) == [0] and gate[1, 0] == .2
        kept, _ = supplier.switch([.2], [price], (step-1)*supplier.UNIT+supplier.BIN)
        assert not len(kept)

    # Solve the entire two-sheet problem directly, grounding one *lower* node.
    chart, d, _ = loops.geometry()
    full = hstack([csc_matrix(-d.sum(axis=1)), d], format="csc")
    n = len(chart.owners)
    cross = eye(n, format="csc")
    same = full.T @ full+cross
    system = bmat([[same, -cross], [-cross, same]], format="csc")[1:, 1:]
    rhs = np.zeros((2*n-1, len(groups)))
    for col, stars in enumerate(groups.values()):
        a, b = stars
        rhs[n-1+list(chart.owners).index(a), col] = 1.
        rhs[n-1+list(chart.owners).index(b), col] = -1.
    costs = (rhs*splu(system).solve(rhs)).sum(axis=0)/12
    for cost, stars in zip(costs, groups.values(), strict=True):
        a, b = stars
        assert abs(cost-double[index[a], index[b]]) < 1e-12

    # Eliminate every hidden terminal, including the unobserved upper holders.
    # The centre-to-centre current fraction must obey the four-step lower bound.
    all_links = bmat([[same, -cross], [-cross, same]], format="csc")
    for v, stars in groups.items():
        sites = sorted(set(stars).union(*stars.values()))
        seen = np.array([n+list(chart.owners).index(i) for i in sites])
        hidden = np.setdiff1d(np.arange(2*n), seen)
        edge = all_links[hidden, :][:, seen].toarray()
        solve = splu(all_links[hidden, :][:, hidden]).solve(edge)
        reduced = all_links[seen, :][:, seen].toarray()-edge.T @ solve
        book = {(i, j): (double[index[i], index[j]],)*2 for i, j in permutations(sites, 2)}
        _, _, limits = inverse.bounds(stars, book)
        a, b = stars
        j, k = sites.index(b), sites.index(a)
        fraction = -reduced[j, k]/reduced[j, j]
        assert 1/256 <= fraction <= limits[a, b]
        for x in (a, v, b):
            assert same[list(chart.owners).index(x), list(chart.owners).index(x)] == 4


def test_resolution_and_injected_cost(bank):
    groups, routes, records = bank
    books = {k: survey.debit(z) for k, z in records.items()}
    for v, stars in groups.items():
        got, ceiling, spans = inverse.bounds(stars, books)
        assert got == v and 0 < 2*ceiling < Fraction(241, 10**9)
        assert len(spans) == 6 and 0 < max(spans.values()) < Fraction(138, 10**9)
        for a, b in spans:
            assert len(routes[inverse.pair(a, b)]) >= 3
        # A nonnegative charge cost on just one orientation cannot slip through.
        offset = survey.UNIT
        raised = {(i, j): tuple(p+(i == v)*offset for p in row)
                  for (i, j), row in books.items()}
        assert 2*inverse.bounds(stars, raised)[1] >= offset
    assert max(map(len, routes.values())) == 5


def test_ambiguous_or_incomplete_book_fails_closed(bank):
    groups, _, records = bank
    stars = groups[1207]
    flat = {key: (1, 1) for key in records}
    with pytest.raises(ValueError, match="transfer"):
        inverse.bounds(stars, flat)
    with pytest.raises(ValueError, match="threshold"):
        survey.scan(survey.UNIT, survey.UNIT+survey.BIN)
    with pytest.raises(ValueError, match="groups"):
        inverse.bounds({1: {2, 3}, 4: {2, 3}}, flat)


def exact_prices(edges, ports):
    """Small rational network. Eliminate hidden holders, then ground each sink."""
    nodes = set().union(*edges)
    links = {k: Fraction(c) for k, c in edges.items()}

    def eliminate(table, x, remaining):
        row = {i: table.get(inverse.pair(i, x), 0) for i in remaining}
        degree = sum(row.values())
        for i, j in combinations(sorted(remaining), 2):
            table[i, j] = table.get((i, j), 0)+row[i]*row[j]/degree

    for x in sorted(nodes-ports):
        nodes.remove(x)
        eliminate(links, x, nodes)
    pairs = {}
    for i, j in combinations(sorted(ports), 2):
        remaining = ports.copy()
        local = links.copy()
        for x in sorted(ports-{i, j}):
            remaining.remove(x)
            eliminate(local, x, remaining)
        pairs[i, j] = 1/local[i, j]
    return pairs, links


def test_other_hidden_networks_and_indistinguishable_series_costs():
    stars = {0: {1, 2, 3}, 4: {3, 5, 6}}
    sites = set(range(7))
    # Heterogeneous stars plus a ring on their four outer sites.
    base = {(0, 1): 2, (0, 2): 5, (0, 3): 11, (3, 4): 13, (4, 5): 3,
            (4, 6): 7, (1, 2): 7, (2, 5): 17, (5, 6): 19, (1, 6): 23}
    extra = {(0, 7): 2, (1, 7): 3, (7, 8): 7, (4, 8): 5, (6, 8): 11}
    for graph in [base, base | extra]:
        pair, links = exact_prices(graph, sites)
        cost = {i: Fraction(i+1, 211) for i in sites}
        for change in (0, 1):
            books = {}
            for i, j in permutations(sites, 2):
                price = pair[inverse.pair(i, j)]+change*(cost[i]+cost[j])
                books[i, j] = (price, price)
            _, bound, span = inverse.bounds(stars, books)
            assert bound >= change*cost[3]
            for (a, b), upper in span.items():
                total = sum(links.get(inverse.pair(b, j), 0) for j in sites-{b})
                assert 0 <= links.get(inverse.pair(a, b), 0)/total <= upper
        # Move each positive holding cost into an unobserved terminal edge.
        equivalent = graph | {(i, i+10): 1/cost[i] for i in sites}
        tied, _ = exact_prices(equivalent, {i+10 for i in sites})
        for i, j in combinations(sorted(sites), 2):
            assert tied[i+10, j+10] == books[i, j][0]


def test_uniform_stars_identify_zero_even_if_the_rest_of_the_sheet_changes():
    stars = {0: {1, 2, 3}, 4: {3, 5, 6}}
    sites = set(range(7))
    graph = {inverse.pair(i, j): i+2 for i, row in stars.items() for j in row}
    graph.update({(1, 7): 2, (2, 7): 3, (5, 7): 5, (6, 7): 7,
                  (1, 5): 11, (2, 6): 13, (1, 6): 17})
    prices, _ = exact_prices(graph, sites)
    sharp = {(i, j): (prices[inverse.pair(i, j)],)*2 for i, j in permutations(sites, 2)}
    v, bound, spans = inverse.bounds(stars, sharp)
    assert v == 3 and bound == 0 and max(spans.values()) == 0
