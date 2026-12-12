"""Check the projector matrices directly, independent of the Gram inversion."""

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_quotient import (
    mixture as m,
)
from model.experiments.joined_seam.current_epoch import PAULI


def primitive(v, w):
    x, y, z = v
    cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    p = (sp.eye(3) - v * v.T - sp.I * cross) / 2
    q = (
        sp.eye(2) + sum((u * s for u, s in zip(w, PAULI, strict=True)), sp.zeros(2))
    ) / 2
    return sp.diag(p, -q)


def test_projectors_and_signed_basis():
    n, w = m.frames()
    h = [primitive(n[:, p], w[:, p]) for p in range(12)]
    for g in h:
        assert (
            (g**2 - sp.diag(g[:3, :3], -g[3:, 3:]))
            .applyfunc(m.canonical)
            .is_zero_matrix
        )
        assert sp.simplify(sp.trace(g[:3, :3])) == 1
        assert sp.trace(g[3:, 3:]).expand() == -1
        assert all(-1 < g[i, i] < 0 for i in (3, 4))
    for a in [sp.zeros(3, 1), *sp.eye(3).columnspace(), -sp.eye(3)[:, 2]]:
        gains = m.weights(a)
        actual = sum((c * op for c, op in zip(gains, h, strict=True)), sp.zeros(5))
        spin = sum((u * s for u, s in zip(a, PAULI, strict=True)), sp.zeros(2))
        target = sp.diag(sp.eye(3) / 3, (spin - sp.eye(2)) / 2)
        assert (actual - target).applyfunc(m.canonical).is_zero_matrix


def test_extreme_faces_and_z_axis():
    feasible, all_sq, fixed_sq = m.certificate()
    w = m.frames()[1]
    assert 0 < fixed_sq < all_sq < 1
    for t in feasible:
        # The active plane is orthogonal to the sum of its three unit normals.
        v = sum((w[:, p] for p in t), sp.zeros(3, 1)).applyfunc(sp.expand)
        slopes = (w.T * v).applyfunc(m.canonical)
        assert (
            max(slopes) > 0
            and tuple(i for i, a in enumerate(slopes) if a == max(slopes)) == t
        )
        assert m.canonical(v.dot(v) - all_sq * (3 * max(slopes)) ** 2) == 0
    z = 1 / (3 * max(w.row(2)))
    assert m.canonical(z**2) == fixed_sq
    for a in (z, -z):
        gains = list(m.weights(sp.Matrix([0, 0, a])).applyfunc(m.canonical))
        assert min(gains) == 0 and gains.count(0) == 2
