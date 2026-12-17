"""First receipts and enrolled walks on the actual DBACXZUTHY station."""

import json
from functools import cache
from hashlib import sha256

import networkx as nx
import numpy as np

from ..world import lens_archive as lens
from .material_rate import OUT, probe

BASE = 1600534000
D, B, A, C, X, Z, U, T, H, Y = HOMES = tuple(BASE + i for i in probe.HOMES)
OTHER = BASE + 557


@cache
def registered():
    survey = probe.path.p.survey
    raw = (survey.HERE / "sites.json").read_bytes()
    bank = json.loads(OUT.read_bytes())
    assert bank["homes"] == list(probe.HOMES)
    assert bank["extract"] == sha256(raw).hexdigest() == survey.PIN
    data = json.loads(raw)
    assert data["base"] == lens.BASE and data["join"] == lens.assess.HASH
    assert bank["manifest"] == data["manifest"] == lens.stream.PIN
    rows = {r[0]: r for r in data["rows"]}
    world = lens.ldc(rows)
    assert len(rows) == 111 and len(world["views"]) == 28
    counts = {row[0]: np.array(row[2]) for row in world["rows"]}
    links = {
        lens.BASE + i: {lens.BASE + j: k for j, k in lens.links(r).items() if k}
        for i, r in rows.items()
    }
    return counts, links, world["views"]


def test_all_projections_and_alias():
    counts, _, views = registered()
    np.testing.assert_array_equal(counts[OTHER], counts[H])
    np.testing.assert_array_equal(counts[X] - counts[C], counts[Z] - counts[A])
    for i, view in enumerate(views):
        q = 1 + (i // 7) % 2
        v, w = np.array([2, q, 1]), np.array([0, q, 1])
        actual = np.array([view[h] for h in HOMES]) - view[C]
        expected = [-3 * v, -2 * v, -v, 0 * v, w, w - v, v, 2 * v, 3 * v, 4 * v]
        np.testing.assert_array_equal(actual, expected)
        assert len({tuple(view[h]) for h in HOMES}) == 10
        assert {h for h, pos in view.items() if pos == view[H]} == {H, OTHER}
        assert {h for h, pos in view.items() if pos == view[Y]} == {Y}


def test_all_probe_distances_and_equal_displacement_control():
    counts, links, _ = registered()
    tree = nx.Graph()
    for (i, j), priority in zip(probe.EDGES, probe.PRIORITY, strict=True):
        a, b = BASE + i, BASE + j
        assert links[a][b] == links[b][a] == priority
        tree.add_edge(a, b)
    assert nx.is_tree(tree) and set(tree) == set(HOMES)
    for start in (H, Y):
        upper = [nx.shortest_path_length(tree, start, end) for end in HOMES[:8]]
        expected = np.array([6, 5, 4, 3, 4, 5, 2, 1]) + int(start == Y)
        np.testing.assert_array_equal(upper, expected)
        # Every one of the three farther receivers gives a matching lower bound.
        for receiver in (4, 5, 6):
            gaps = [(counts[end] - counts[start])[receiver] for end in HOMES[:8]]
            np.testing.assert_array_equal(gaps, expected)

    for a, b in ((C, X), (H, T)):
        assert tree.has_edge(a, b)
    for a, b, c, d in ((A, C, X, Z), (OTHER, Y, H, T)):
        # Both complete endpoint neighbourhoods, including external slots.
        assert d not in links[a] and a not in links[d]
        assert links[a].keys().isdisjoint(links[d])
        for x, y in ((a, b), (b, c), (c, d)):
            assert links[x][y] == links[y][x] > 0
