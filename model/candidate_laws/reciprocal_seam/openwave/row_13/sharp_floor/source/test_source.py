"""Independent sharp replay, exact colour constraints and timing check."""

from fractions import Fraction as F
from itertools import product, combinations
import json

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_13.sharp_floor.source import (
    prepare,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire


R = json.loads((prepare.HERE / "result.json").read_bytes())


def test_receipt():
    assert prepare.run() == R


def test_direct_current():
    data, graph = support.source()
    assert (R["manifest_sha256"], R["archive_sha256"]) == (
        data["level1_manifest_sha256"],
        data["sphere_sha256"],
    )
    D = nx.incidence_matrix(graph, nodelist=range(80), oriented=True).toarray()
    stations = [0, 3, 16, 9, 6, 37, 8, 4, 11]
    q = np.zeros(80)
    q[stations] = [-3, 1, 1, -3, 1, 1, 0, 1, 1]
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    np.testing.assert_allclose(e, np.rint(e), atol=1e-12)
    np.testing.assert_allclose(e @ e, 6, atol=1e-12)
    assert nx.is_connected(graph.subgraph(stations))
    assert min(nx.shortest_path_length(graph, u, 38) for u in stations) == 2
    assert [set(graph[u]) & set(graph[v]) for u, v in R["odd_certain"]] == [
        {0},
        {9},
        {8},
    ]
    # Independent path reductions. A lower that leaves its centre writes
    # three from 0 to 8 or 9 to 38 on top of the opening gradient.
    for side in R["outputs"]:
        field = np.rint(e)
        end = q.copy()
        for symbol, path in zip(side, [[0, 4, 8], [9, 37, 39, 38]], strict=True):
            if symbol == "U":
                end[path[0]] = 0
                end[path[-1]] = -3
                for u, v in zip(path[:-1], path[1:], strict=True):
                    field += 3 * D[u] * (D[v] != 0)
        np.testing.assert_array_equal(D @ field, end)
        assert F(int(field @ field), 18) == F(R["outputs"][side]["work"])
        assert F(R["outputs"][side]["probability"]) == F(1, 4)


def test_odd_support():
    # Determine the dimension fixed by five odd tests on all 3^6 words.
    graph = nx.Graph()
    for w in product(range(3), repeat=6):
        for indices in [
            (1, 0, 2, 3, 4, 5),
            (0, 1, 3, 2, 4, 5),
            (0, 1, 2, 3, 5, 4),
            (2, 3, 0, 1, 4, 5),
            (0, 1, 4, 5, 2, 3),
        ]:
            graph.add_edge(w, tuple(w[i] for i in indices))
    viable = [
        v for v in nx.connected_components(graph) if nx.is_bipartite(graph.subgraph(v))
    ]
    assert len(viable) == 1 and len(viable[0]) == 48
    signs = nx.bipartite.color(graph.subgraph(viable[0]))
    for i, j in [(0, 1), (2, 3), (4, 5)]:
        assert all(w[i] != w[j] for w in signs)
    for i, j in [(0, 2), (0, 4), (2, 4)]:
        assert all(set(w[i : i + 2]) != set(w[j : j + 2]) for w in signs)
    tensor = np.zeros((3,) * 6)
    for word, s in signs.items():
        tensor[word] = (1 - 2 * s) / np.sqrt(48)
    counts = {}
    for n in (1, 2, 3):
        for left in combinations(range(6), n):
            if n == 3 and 0 not in left:
                continue
            B = np.moveaxis(tensor, left, range(n)).reshape(3**n, -1)
            bound = np.linalg.svd(B, compute_uv=False)[0] ** 2
            key = str(F(bound).limit_denominator(48))
            counts[key] = counts.get(key, 0) + 1
    assert counts == R["split_overlap_bounds"]
    # All cross-pair overlaps vanish on that unique alternating vector.
    for i, j in product(range(6), repeat=2):
        if i // 2 == j // 2:
            continue
        total = 0
        for w, s in signs.items():
            z = list(w)
            z[i], z[j] = w[j], w[i]
            if tuple(z) in signs:
                total += 1 if signs[tuple(z)] == s else -1
        assert total == 0


def test_delay():
    chart, C, area, D, _, _ = acquire.chart(1)
    x = -D.toarray()[[0, 9]].sum(0)
    park = np.zeros(105)
    for link in [(4, 8), (37, 39)]:
        park[chart.seams.index(link)] = -1
    e = x + park
    b = -(C.T @ e) / (3 * area)
    e = e + C @ b / 3 - park
    for _ in range(4):
        np.testing.assert_allclose(D @ e, D @ x, atol=1e-12)
        work = (e @ e + b @ (area * b) - b @ (C.T @ e) / 3) / 18
        assert abs(float(F(R["delayed"]["work"])) - work) < 1e-12
        b -= (C.T @ e) / (3 * area)
        e += C @ b / 3


def test_detector_bounds():
    # On three antisymmetric pairs verify the S3 gap, sign vector and
    # one-versus-two reductions for the three different whole-group splits.
    basis = list(product(range(3), repeat=3))
    eye = np.eye(27, dtype=int)
    plus = [
        np.array([eye[basis.index(x)] for x in perm])
        for perm in ([(b, a, c) for a, b, c in basis], [(a, c, b) for a, b, c in basis])
    ]
    X = sum(plus)
    assert not ((X @ X - eye) @ (X @ X - 4 * eye)).any()
    vals, vecs = np.linalg.eigh(2 * eye + X)
    assert abs(vals[0]) < 1e-12 and abs(vals[1] - 1) < 1e-12
    for axis in range(3):
        mat = np.moveaxis(vecs[:, 0].reshape(3, 3, 3), axis, 0).reshape(3, 9)
        np.testing.assert_allclose(mat @ mat.T, np.eye(3) / 3, atol=1e-12)
