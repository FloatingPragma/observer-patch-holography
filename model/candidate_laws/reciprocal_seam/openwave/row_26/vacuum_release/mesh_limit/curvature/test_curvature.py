"""Independent graph and product-rule checks on the local inequalities."""

from fractions import Fraction as Q

import networkx as nx
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.curvature.local import (
    canonical,
    certify,
    direct,
    extension,
    pivots,
    reduced,
    squares,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.curvature.measure import (
    MOTIFS,
    scan,
)


def subdivide(k):
    # Construct a separate class-I triangulation by rational vertex labels.
    mesh = nx.Graph()
    ico = nx.icosahedral_graph()
    faces = [t for t in nx.enumerate_all_cliques(ico) if len(t) == 3]
    assert len(faces) == 20
    for a, b, c in faces:

        def vertex(i, j):
            pts = ((a, i), (b, j), (c, k - i - j))
            return tuple(sorted((v, n) for v, n in pts if n))

        for i in range(k + 1):
            for j in range(k + 1 - i):
                for s, t in ((i + 1, j), (i, j + 1), (i + 1, j - 1)):
                    if t >= 0 and s + t <= k:
                        mesh.add_edge(vertex(i, j), vertex(s, t))
    return mesh


def test_non_dyadic_subdivision():
    graph = nx.convert_node_labels_to_integers(subdivide(9))
    assert len(graph) == 812
    assert scan(graph)["counts"] == dict(pole=12, neighbor=60, flat=740)
    # Independent Γ,Γ₂ from the generator product rule on all nodes.
    f = {i: Q((i * 131) % 71 - 35, 13) for i in graph}

    def L(v):
        return {
            i: 6 * (sum(v[j] for j in graph[i]) / graph.degree(i) - v[i]) for i in graph
        }

    def carr(v, w):
        lv, lw = L(v), L(w)
        z = L({i: v[i] * w[i] for i in graph})
        return {i: (z[i] - v[i] * lw[i] - w[i] * lv[i]) / 2 for i in graph}

    first = L(f)
    a, b = L(carr(f, f)), carr(f, first)
    assert all(a[i] / 2 - b[i] >= first[i] ** 2 / 4 for i in graph)


@pytest.mark.parametrize("signature", MOTIFS.values())
def test_shift_and_exact_squares(signature):
    q = certify(signature)
    d, fans = signature
    for j in range(5):
        v = [Q((i + 3 * j) ** 3 % 19, 7) for i in range(len(d) + len(fans))]
        x = Q(2 - j, 3)
        measured = direct(signature, [k + x for k in v], x)
        assert measured == direct(signature, v)
        assert measured[0] == measured[1] ** 2 / 4 + squares(signature, v)
        minimized = extension(signature, v[: len(d)])
        assert direct(signature, minimized)[0] <= measured[0]
    assert int(q["polarization_checks"]) == sum(range(1, len(d) + len(fans) + 1))


def test_sharpness_and_falsifier():
    for n in (5, 6):
        sig = canonical(n)
        assert direct(sig, extension(sig, [1] * n)) == (9, 6)
        with pytest.raises(ValueError, match="pivot"):
            pivots(reduced(sig, Q(1, 3)))
    sig = canonical(7)
    assert direct(sig, extension(sig, [2, 1, 0, -2, -2, 0, 1])) == (Q(-18, 7), 0)
    with pytest.raises(ValueError, match="pivot"):
        pivots(reduced(sig, Q()))
