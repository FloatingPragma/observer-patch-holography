"""Independent Collider check on all 21 launching seams of the first example."""

from fractions import Fraction
from itertools import permutations
import json
from types import SimpleNamespace

import networkx as nx
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_28.clock_ring import (
    measure as ring,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.common_cut import read


def preparation(graph, path):
    """Rebuild the two oriented launches with their own balanced initial fields."""
    gate = read.pilot.act.gate
    local = nx.ego_graph(graph, path[0], radius=3)
    held, pulse, _ = gate.reference(local, path, 1)
    tree = nx.Graph([path])
    tree.add_edges_from(
        nx.bfs_edges(local.subgraph([path[0], *held]), path[0], sort_neighbors=sorted)
    )
    labels = {path[0]: 1, path[1]: 4, **dict(zip(held, (2, 3, 5), strict=True))}
    parked = gate.fields(tree, labels)
    swapped, delta = gate.apply(labels, parked, [path])
    assert pulse == delta
    active = gate.fields(tree, swapped)
    assert all(active[e] - parked[e] == delta.get(e, 0) for e in active)
    restored, undo = gate.apply(swapped, active, [path[::-1]])
    assert restored == labels and undo == {e: -x for e, x in delta.items()}
    return held, delta, (parked, active, gate.fields(tree, restored))


@pytest.mark.collider
def test_seven_station_engine():
    record = read.record()
    assert json.loads(json.dumps(record)) == json.loads(
        (read.HERE / "record.json").read_text()
    )
    ex = record["example"]
    src, cols, n, _, _, _, graph, *_ = read.pilot.geometry()
    assert (
        src["ports_sha256"] == record["ports"]
        and src["manifests_sha256"] == record["manifests"]
    )
    script = ring.LDC / "science/sphere_light/light.py"
    assert (
        ring.digest(script)
        == "83de7597c8430b83ea5b318255454fcf602e94d2fa5b7fe1d8b3213a2d7644df"
    )
    light = ring.old.load(script)
    edges = sorted(set().union(*cols))
    index = {e: i for i, e in enumerate(edges)}
    row, col, val = zip(
        *((index[e], j, w) for j, face in enumerate(cols) for e, w in face.items()),
        strict=True,
    )
    matrix = coo_matrix((val, (row, col)), shape=(len(edges), len(cols))).tocsr()
    engine = light.Stepper(SimpleNamespace(C=matrix, area=lambda _: np.asarray(n) / 6))
    assert engine.h == 1 / 3 and engine.bound <= 12 + 1e-12
    owners = ex["owners"]
    slots = [(u, e) for u, bank in zip(owners, ex["banks"], strict=True) for e in bank]
    slot_edges = [e for u, e in slots]
    assert len(set(slot_edges)) == len(slots) == 21
    paths = {a["edge"]: a["launch"] for a in ex["preparations"]}
    # Separate copies per orientation and arm. Reverse the real exchange,
    # including the appropriate balancing carriers at the moving end.
    electric = np.zeros((len(edges), 2, 21, 3))
    signs = np.zeros((2, 21))
    for j, e in enumerate(slot_edges):
        path, original = paths[e]
        for d, route in enumerate((path, path[::-1])):
            held, delta, arms = preparation(graph, route)
            if d == 0:
                assert held == original
            signs[d, j] = delta[e]
            for k, field in enumerate(arms):
                for edge, v in field.items():
                    electric[index[edge], d, j, k] = v
    np.testing.assert_array_equal(signs[0], -signs[1])
    assert np.all(abs(signs) == 1)
    electric = electric.reshape(len(edges), -1)
    magnetic = np.zeros((len(n), electric.shape[1]))
    orient = np.array([1 if u == e[0] else -1 for u, e in slots])
    take = [index[e] for e in slot_edges]
    threshold = min(map(Fraction, record["minimum"])) / 2
    assert threshold > 1e-12
    arrivals = np.zeros((2, 7, 7), dtype=int)
    for step in range(2):
        engine.step(electric, magnetic)
        arms = electric.reshape(len(edges), 2, 21, 3)
        np.testing.assert_allclose(arms[..., 0], arms[..., 2], atol=1e-12, rtol=0)
        change = (arms[take, ..., 1] - arms[take, ..., 0]).transpose(1, 2, 0)
        outward = (
            change * orient[None, None, :] * orient[None, :, None] / signs[:, :, None]
        )
        for a, b in permutations(range(7), 2):
            key = f"{min(a, b)}{max(a, b)}"
            exact = ex["readings"][key][step]
            expected = np.array([float(Fraction(v)) for v in exact]).reshape(3, 3)
            if a > b:
                expected = expected.T
            for d, block in enumerate(outward[:, 3 * a : 3 * a + 3, 3 * b : 3 * b + 3]):
                np.testing.assert_allclose(block, expected, rtol=0, atol=1e-12)
                if arrivals[d, a, b] == 0 and np.max(np.abs(block)) > float(threshold):
                    arrivals[d, a, b] = step + 1
    for times in arrivals:
        assert [
            "".join(str(t) if t or j == i else "-" for j, t in enumerate(row))
            for i, row in enumerate(times)
        ] == ex["timing"]
