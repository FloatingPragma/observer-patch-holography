"""Independent gradient count, local symmetry and gate controls."""

from itertools import combinations
import networkx as nx
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_13.field_tags.isolation import (
    audit as a,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.released_field.complete_sphere import (
    Meter,
)


def test_matching_by_laplacian():
    chart, _, _, D, _, sha = a.acquire.chart(1)
    g = nx.Graph(chart.seams)
    m = Meter(g)
    response = D.toarray().astype(int).astype(object)
    data = a.run()
    assert sha == data["archive_sha256"]
    for row in data["branches"]:
        q = np.zeros(80, dtype=int)
        q[list(a.TIPS)] = 1
        q[row["lower"]] = -3
        candidates = [k for k, (i, j) in enumerate(chart.seams) if q[i] != q[j]]
        good = []
        count = 0
        for n in range(1, 9):
            for items in combinations(candidates, n):
                vertices = [u for k in items for u in chart.seams[k]]
                if len(set(vertices)) != len(vertices):
                    continue
                count += 1
                r = q.copy()
                for k in items:
                    i, j = chart.seams[k]
                    r[i], r[j] = r[j], r[i]
                gradient = (r - q) @ m.exact @ response
                if set(np.flatnonzero(gradient)) <= set(items):
                    good.append(items)
                    assert (
                        r @ m.exact @ r - q @ m.exact @ q
                        == row["bridge_work18"] * m.den
                    )
        assert count == row["matchings"] and good == [(chart.seams.index((17, 19)),)]
        zero = {u for u in a.ALL if q[u] == 0}
        distance = nx.multi_source_dijkstra(g, set(g) - a.ALL)[0]
        assert min(distance[u] for u in zero) == row["occupancy_width"]


def test_schur_and_failed_pair():
    # The 3x3 matrix units generate all complexified generators together
    # with the scalar. On two colours the commutant has dimension two.
    identity = np.eye(3)
    rows = []
    for e in np.eye(9).reshape(9, 3, 3):
        Z = np.kron(identity, e) + np.kron(e, identity)
        rows.append(np.kron(Z, np.eye(9)) - np.kron(np.eye(9), Z.T))
    assert np.linalg.matrix_rank(np.vstack(rows)) == 79
    words = a.colour_arms()[0]
    v = np.zeros([3] * 6)
    for w, sign in words.items():
        v[tuple(x - 1 for x in w)] = sign
    assert np.all(v.swapaxes(2, 3) == -v)
    changed = v.swapaxes(2, 4)
    assert (changed * changed.swapaxes(2, 3)).sum() == 0
    # A single colour-dependent phase on holder 14 also breaks its pair.
    tagged = v.copy()
    tagged[:, :, 0] *= -1
    assert (tagged * tagged.swapaxes(2, 3)).sum() > -48


def test_forced_but_not_creation():
    # Alter only a neighbour. Neither the order nor the setup is universal.
    chart, *_ = a.acquire.chart(1)
    graph = nx.Graph(chart.seams)
    assert len(a.source(graph)) == 4
    x = [0] * 80
    x[32] = x[17] = 6
    for i in a.TIPS:
        x[i] = 1
    x[35], x[34] = x[34], x[35]
    assert {v for v in graph[32] if x[v] == 0} == {35, 70}
