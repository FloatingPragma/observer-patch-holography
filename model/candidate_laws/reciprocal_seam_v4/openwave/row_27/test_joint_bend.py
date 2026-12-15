"""Keep both independent ends of each calibrated Level 4 port reading."""

from functools import lru_cache
from itertools import pairwise
import json
import networkx as nx
import numpy as np
import sympy as sp

from ..row_26 import bend_action as act, slab


@lru_cache(maxsize=1)
def survey():
    arm, names, _, inc, pairs = slab.chart(4)
    saved = json.loads(slab.OUT.read_text())[3]
    assert saved["manifest_sha256"] == act.MANIFEST
    assert saved["archive_sha256"] == arm["archive_sha256"]
    paths = {}
    for (i, j), (p, q) in zip(inc.indices.reshape(-1, 2), pairs, strict=True):
        paths[names[i], names[j]] = p, q
        paths[names[j], names[i]] = q, p
    ports = [paths[k] for k in pairwise(act.HOLDERS)]
    assert ports == [(1, 2), (1, 2), (0, 3), (2, 1), (2, 0)]
    gram, (a, b) = slab.pilot()
    # Divide each 12-setting difference vector by 2, retaining both reports.
    reports = gram.T / 2
    np.testing.assert_allclose(reports @ reports.T, gram, atol=2e-15, rtol=0)
    u, v = reports[1], reports[0]
    side = np.stack(
        [
            [reports[p], -reports[q]][:: (1 if i % 2 == 0 else -1)]
            for i, (p, q) in enumerate(ports)
        ]
    )
    np.testing.assert_allclose(
        side, [[u, u], [u, u], [v, v], [-u, -u], [-u, -v]], atol=2e-15, rtol=0
    )
    # Orthonormal frame built from the two measured pilot directions.
    x = (v + u) / (2 * a)
    y = (v - u) / (2 * b)
    frame = np.stack([np.r_[x, x], np.r_[y, y], np.r_[y, -y]]) / np.sqrt(2)
    steps = side.reshape(5, -1) / np.sqrt(2)
    d = steps @ frame.T
    np.testing.assert_allclose(frame @ frame.T, np.eye(3), atol=2e-15, rtol=0)
    np.testing.assert_allclose(d @ frame, steps, atol=2e-15, rtol=0)
    return side, d, a, b, paths, reports


def test_team_choice_and_closed_path():
    _, _, a, b, paths, reports = survey()
    network = nx.Graph()
    unequal = nx.Graph()
    for (i, j), (p, q) in paths.items():
        if i < j:
            network.add_edge(i, j)
            if reports[p] @ -reports[q] < 0.99:
                unequal.add_edge(i, j)
    assert (len(unequal), unequal.size()) == (3284, 1672)
    assert nx.is_forest(unequal)
    assert nx.node_connected_component(unequal, 483) == {483, 480}
    bridges = {frozenset(edge) for edge in nx.bridges(network)}
    assert all(frozenset(link) in bridges for link in pairwise(act.HOLDERS))
    cycle = (320, 128, 1536, 3968, 1344, 320)
    ports = [paths[k] for k in pairwise(cycle)]
    assert ports == [(1, 2), (0, 3), (10, 8), (2, 1), (3, 0)]
    # Only one step has unequal reports, so changing any team labels can
    # exchange the two components of the sum but cannot shorten it.
    left, right = (reports[list(col)] for col in zip(*ports, strict=True))
    right = -right
    ix = [0, 1, 3, 4]
    np.testing.assert_allclose(left[ix], right[ix], atol=2e-15, rtol=0)
    np.testing.assert_allclose(left[ix].sum(0), 0, atol=2e-15)
    for x, y in ((left, right), (right, left)):
        net = np.stack([x.sum(0), y.sum(0)])
        assert abs(np.linalg.norm(net) / np.sqrt(2) - 1) < 2e-15
        assert abs(np.linalg.norm(net.mean(0)) - a) < 2e-15
        assert abs(np.linalg.norm(net[0] - net[1]) / 2 - b) < 2e-15


def test_measured_vectors_and_obstruction():
    side, d, a, b, _, _ = survey()
    c = 1 / np.sqrt(5)
    np.testing.assert_allclose(d[:, :2], act.DISPLACEMENTS * [a, b], atol=2e-15, rtol=0)
    np.testing.assert_allclose(d[:, 2], [0, 0, 0, 0, b], atol=2e-15, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(d, axis=1), 1, atol=2e-15, rtol=0)
    np.testing.assert_allclose((side[0] * side[4]).sum(1), [-1, -c], atol=2e-15, rtol=0)
    np.testing.assert_allclose(d.sum(0) @ -d[-1], c, atol=2e-15, rtol=0)
    np.testing.assert_allclose(d[1:4].sum(0), d[2], atol=2e-15, rtol=0)
    assert 1 - a > 2 * np.sqrt(12) * 0.02
    # Common rotation invariance, identical treatment of the teams, unit lengths.
    f, g = sp.symbols("f g")
    assert sp.solve([2 * f + 2 * g - 1, 2 * f + 2 * g / sp.sqrt(5) - 1], [f, g]) == {
        f: sp.Rational(1, 2),
        g: 0,
    }


def test_force_from_colour_and_virtual_work():
    _, d, a, b, _, _ = survey()
    row = json.loads(act.OUT.read_text())
    assert row == act.report()
    coeff = act.price(4, 3)
    for trial, strength in (("matched", 1), ("quadrature", 0)):
        case = row[trial]
        samples = [act.reading(case[side]) for side in ("plus", "minus")]
        (p, q, j, stress) = [x - y for x, y in zip(*samples, strict=True)]
        np.testing.assert_array_equal(q, strength * np.eye(6)[1:5] / 2)
        np.testing.assert_array_equal(j, strength * np.eye(5)[1:] / 2)
        momentum = j @ d
        np.testing.assert_allclose(
            np.linalg.norm(momentum, axis=1), strength / 2, atol=2e-15, rtol=0
        )
        corner = np.diff(np.pad(d, ((1, 1), (0, 0))), axis=0)
        forces = stress @ corner
        np.testing.assert_allclose(
            forces, np.diff(momentum, axis=0), atol=2e-15, rtol=0
        )
        target = np.array([[0, b, 0], [-a, 0, 0], [0, -b / 2, b / 2]]) * strength
        np.testing.assert_allclose(forces, target, atol=2e-15, rtol=0)
        # Unit virtual displacement of holder 483 in the difference direction,
        # all link midpoints held fixed. Infer from active contacts only.
        assert abs(coeff).sum() <= 11
        np.testing.assert_allclose(
            (coeff * p).sum() * corner[4, 2], forces[-1, 2], atol=1e-14
        )
        # With unit spacing the fractional-length control now agrees on all links.
        np.testing.assert_allclose(d / (d * d).sum(1)[:, None], d, atol=2e-15, rtol=0)
    for side, expected in (("plus", 0.15725271), ("minus", 0.41347868)):
        _, q, j, _ = act.reading(row["matched"][side])
        velocity = j @ d / q.sum(1)[:, None]
        assert abs(np.linalg.norm(velocity[-1]) - expected) < 1e-8
        assert np.max(np.linalg.norm(velocity, axis=1)) < np.sqrt(2 / 3)


def test_positive_score_bound():
    # The two disjoint active signs are commuting projectors.
    assert all(2 * (p - q) ** 2 <= 2 * (p + q) for p in (0, 1) for q in (0, 1))
    w, x, y = sp.symbols("w x y", real=True)
    assert sp.expand((x - y) ** 2 + (x + y) ** 2 - 2 * (x * x + y * y)) == 0
    assert (
        sp.expand(2 * w * w / 3 - x * (2 * w - 3 * x / 2) - (2 * w - 3 * x) ** 2 / 6)
        == 0
    )
