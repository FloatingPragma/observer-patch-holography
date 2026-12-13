"""One-contact and accumulated shift alphabets on a balanced Level 1 replica."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, product

import networkx as nx

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire

RING = (1, 25, 66, 28, 18, 1)
SITES = tuple(range(7))
WEAK = (0, 4, 5, 6)
INITIAL = (SITES + (1, 2, 3)) * 2 + (0,) * 60


def table(u):
    return (0, 1, 1, 1, u, -3 - u, -3)


def differences(values):
    return {a - b for a, b in product(values, repeat=2)}


def multiplicity(values, visits):
    """Independent increments. Keep only the sum on the observed seam."""
    shifts = differences(values)
    result = {0}
    for _ in range(visits):
        result = {s + t for s in result for t in shifts}
    return result


def spectrum():
    """All real cases. Distinct affine functions meet only at the listed points."""
    forms = [(0, 0), (0, 1), (1, 0), (-1, -3), (0, -3)]
    changes = {(a - c, b - d) for (a, b), (c, d) in product(forms, repeat=2)}
    special = {F(d - b, a - c) for (a, b), (c, d) in combinations(changes, 2) if a != c}
    sizes = {u: len(differences(table(u))) for u in special}
    assert len(changes) == 17
    assert set(sizes.values()) == {7, 9, 11, 13, 15}
    assert {u for u, n in sizes.items() if n <= 8} == {0, -3}
    assert {u for u, n in sizes.items() if n == 9} == {-1, -2, -4, 1}
    print(
        "Exceptional real inputs by signed count",
        dict(sorted(Counter(sizes.values()).items())),
    )
    print("Other real inputs", len(changes))


def path_swap(path):
    edges = list(pairwise(path))
    return edges + edges[-2::-1]


def chart(mounted):
    t, _, _, _, _, digest = acquire.chart(1, mounted)
    assert digest == "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
    graph = nx.Graph(t.seams)
    assert set(graph) == set(range(80)) and all(
        graph.has_edge(*e) for e in pairwise(RING)
    )
    graph.remove_edge(1, 25)
    tree = nx.bfs_tree(graph, 1, sort_neighbors=sorted).to_undirected()
    assert len(tree) == 80
    return tree


def prepare(tree, a, b):
    """Send the requested labels to 1 and 25. No charge input or target seam."""
    slots = list(INITIAL)
    route = []
    for site, label in ((1, a), (25, b)):
        other = next(
            i for i, x in enumerate(slots) if x == label and (site == 1 or i != 1)
        )
        route.extend(path_swap(nx.shortest_path(tree, other, site)))
        slots[site], slots[other] = slots[other], slots[site]
    return route


def balanced(tree, q):
    # Place each subtree charge on the edge from its root towards its parent.
    load = [q[x] for x in INITIAL]
    flux = Counter()
    for parent, child in reversed(list(nx.bfs_edges(tree, 1))):
        flux[child, parent] = load[child]
        flux[parent, child] = -load[child]
        load[parent] += load[child]
    assert load[1] == 0
    assert all(sum(flux[i, j] for j in tree[i]) == q[INITIAL[i]] for i in tree)
    assert flux[1, 25] == 0
    return flux


def booking(opening, q, a, b, route):
    x = list(INITIAL)
    field = opening.copy()

    def swap(i, j):
        old, peer = x[i], x[j]
        term = electric.swap_term(old, peer)
        x[i], x[j] = term.left, term.right
        assert (x[i], x[j], term.amplitude) == (peer, old, 1)
        change = q[x[i]] - q[old]
        assert q[x[j]] - q[peer] == -change
        if q == electric.CHARGE_THIRDS:
            assert term.flux == change
        field[i, j] += change
        field[j, i] -= change

    for e in route:
        swap(*e)
    assert (x[1], x[25]) == (a, b)
    assert field[1, 25] == 0
    swap(1, 25)
    delta = field[1, 25]
    assert field[25, 1] == -delta
    for e in path_swap(RING[1:]) + route[::-1]:
        swap(*e)
    assert tuple(x) == INITIAL
    expected = opening.copy()
    for i, j in pairwise(RING):
        expected[i, j] += delta
        expected[j, i] -= delta
    assert field == expected
    return delta


def check(tree, routes, u):
    q = table(u)
    opening = balanced(tree, q)
    observed = {
        pair: booking(opening, q, *pair, route) for pair, route in routes.items()
    }
    assert set(observed.values()) == differences(q)
    weak = [q[i] for i in WEAK]
    assert {observed[i, j] for i, j in product(WEAK, repeat=2)} == differences(weak)
    primary = set()
    for a, b in routes:
        for term in electric.repair_terms(a, b):
            change = q[term.left] - q[a]
            assert change == q[b] - q[term.right]
            if q == electric.CHARGE_THIRDS:
                assert term.flux == change
            primary.add(change)
    assert primary == {0, u, -u, -3 - u, 3 + u}
    assert primary <= differences(weak)
    return [len(primary), len(differences(weak))] + [
        len(multiplicity(q, k)) for k in (1, 2, 3)
    ]


def run(mounted=False):
    assert electric.CHARGE_THIRDS == table(0)
    spectrum()
    tree = chart(mounted)
    routes = {pair: prepare(tree, *pair) for pair in product(SITES, repeat=2)}
    print("u  primary  weak  all  two-sum  three-sum")
    for u, expected in [
        (0, [3, 3, 7, 17, 25]),
        (-3, [3, 3, 7, 17, 25]),
        (-1, [5, 7, 9, 17, 25]),
        (1, [5, 9, 9, 21, 31]),
        (F(-3, 2), [3, 5, 11, 31, 47]),
        (F(-3, 4), [5, 9, 17, 59, 91]),
        (-99, [5, 9, 17, 73, 167]),
    ]:
        result = check(tree, routes, u)
        print(u, *result)
        assert result == expected
    for n in range(2, 10):
        assert (
            multiplicity(table(-1), n)
            == multiplicity(table(0), n)
            == set(range(-4 * n, 4 * n + 1))
        )
    # Without the measured ratio even the one-contact count can tie.
    assert differences([0, 1, 3]) == differences([0, 1, 2, 3])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    run(parser.parse_args().archive)
