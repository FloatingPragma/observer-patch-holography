"""Shortest reversible staging on the six enrolled homes, before free release."""

from collections import deque
from itertools import combinations, permutations

import numpy as np

from ..row_26 import member_duration as md

EDGES = ((0, 2), (4, 5), (0, 1), (2, 4), (3, 5))
TOKEN = {"a": (0,), "b": (3, 4), "c": (1,)}
SLOTS = (0, 2, 3)
# Destination of each stock in SLOTS order.
ROUTES = {
    SLOTS: "",
    (2, 0, 3): "a",
    (0, 3, 2): "bcb",
    (2, 3, 0): "bcba",
    (3, 0, 2): "abcb",
    (3, 2, 0): "abcba",
}


def move(places, layer):
    p = list(range(6))
    for k in layer:
        i, j = EDGES[k]
        p[i], p[j] = j, i
    return tuple(p[i] for i in places)


def distances(layers):
    # Track the three neutral destinations only. Even freely reordering the
    # other stocks cannot lower these minima.
    d = {SLOTS: 0}
    todo = deque([SLOTS])
    while todo:
        x = todo.popleft()
        for layer in layers:
            y = move(x, layer)
            if y not in d:
                todo.append(y)
                d[y] = d[x] + 1
    assert len(d) == 120
    return d


def test_symmetry_and_shortest_bookings():
    path = {frozenset(e) for e in EDGES}
    automorphisms = [
        p
        for p in permutations(range(6))
        if {frozenset((p[i], p[j])) for i, j in EDGES} == path
    ]
    assert automorphisms == [tuple(range(6)), (5, 3, 4, 1, 2, 0)]
    assert set(automorphisms[1][j] for j in SLOTS).isdisjoint(SLOTS)
    matchings = [
        p
        for n in (1, 2, 3)
        for p in combinations(range(5), n)
        if len({v for k in p for v in EDGES[k]}) == 2 * n
    ]
    depth = distances(matchings)
    count = distances([p for p in matchings if len(p) == 1])
    assert set(ROUTES) == set(permutations(SLOTS))
    for target, route in ROUTES.items():
        p = tuple(range(6))
        for letter in route:
            p = move(p, TOKEN[letter])
        assert tuple(p[i] for i in SLOTS) == target
        assert all(p[i] == i for i in (1, 4, 5))
        assert depth[target] == len(route)
        assert count[target] == sum(len(TOKEN[t]) for t in route)


def test_links_and_detector_settings():
    key, homes = md.v.find(md.GROUP)
    assert homes[4] == 1359201945
    for f, rates in [
        (0, [0.357137, 0.351249, 0.387114]),
        (-1, [0.356898, 0.355397, 0.376005]),
    ]:
        _, sector, gates, lower, states = md.second.apparatus(key, f)
        assert sector.edges == EDGES and sector.layers == ((0, 1), (2, 3, 4))
        idx = np.argmax(states[:, 1:], axis=0)
        assert [sector.words[i].index(0) for i in idx] == list(SLOTS)
        flux = np.array(sector.fluxes)
        np.testing.assert_array_equal(flux[idx], [[f, f, -f, -f, -f]] * 3)
        # Every word with at most one changed link has no pair of neutrals
        # on 45, and link 45 itself is unchanged throughout this subgraph.
        low = np.count_nonzero(flux != flux[idx[0]], axis=1) <= 1
        assert np.all(flux[low, 1] == f)
        assert np.all(lower[low, 4] + lower[low, 5] >= 1)
        for target, route in ROUTES.items():
            at = idx.copy()
            peak = 0
            for letter in route:
                for k in TOKEN[letter]:
                    at = sector.swaps[k, at]
                assert np.all(flux[at] == flux[at[0]])
                peak = max(peak, sum(flux[at[0]] ** 2) - 5 * f**2)
            assert peak == (2 * (9 + 6 * f) if target[2] != 3 else 0)
            np.testing.assert_array_equal(flux[at], flux[idx])
            np.testing.assert_array_equal(at, idx[[SLOTS.index(i) for i in target]])
        u, d = md.sweep(sector, gates)
        first = md.contrast(d, states)
        np.testing.assert_allclose(
            first.diagonal(), [np.pi / 8, np.pi / 8, 0], atol=1e-13, rtol=0
        )
        pilot = (abs(u @ u @ states[:, 1:]) ** 2).T @ lower[:, 4]
        np.testing.assert_allclose(pilot, rates, rtol=0, atol=5e-7)
        assert np.diff(np.sort(pilot)).min() > 0.00149
        delayed = md.contrast(md.finite(u, d), states).diagonal().real
        assert np.diff(np.sort(delayed)).min() > 0.0108
