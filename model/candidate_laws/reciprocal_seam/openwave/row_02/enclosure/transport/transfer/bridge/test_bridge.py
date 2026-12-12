"""Independently contract the two bridges, the clock and the signed echo."""

from cmath import exp
from fractions import Fraction as F
import json
from math import isclose

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.bridge import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())


def test_leaf_and_control():
    assert m.run() == DATA
    edges, _, _, face, _ = m.static.chart()
    for i, j in [(696, 676), (677, 679)]:
        assert [
            p for p, g, _ in DATA["owners"][str(i)]["peer_guard_rank"] if g != 3
        ] == [j]
        assert not any(face[edges.index(tuple(sorted((i, j)))), :])
    # Masking the faces would falsely pass the central contact.
    assert sum(x * x for x in face[edges.index((676, 679)), :]) == 2
    # Starting from the seated lower at 664, use the registered paths literally.
    tags = {x: x for edge in edges for x in edge}
    for path in DATA["paths"]:
        for a, b in path + path[-2::-1]:
            assert (a, b) in edges
            tags[a], tags[b] = tags[b], tags[a]
    assert {k: v for k, v in tags.items() if k != v} == {
        696: 664,
        664: 696,
        679: 999,
        999: 679,
    }


def test_local_clock_and_paired_delivery():
    phases = []
    for contact in DATA["contacts"]:
        # c4 phases of the two individual dressed orders.
        b, mved = [exp(-1j * contact[key] ** 2 / 108) for key in ("before", "after")]
        relative = b.conjugate() * mved
        assert isclose((1 + relative.imag) / 2, contact["plus_y"], abs_tol=1e-12)
        phases.append(relative)
    assert abs(phases[0] * phases[1] - 1) < 1e-14
    # With the hub-to-hub baseline normalized to one, separate any two
    # displacements and recover the required transfer of moment.
    a, d, price = sp.symbols("a d price", real=True)
    initial = price * a + (a + 0) / 8 + price * 1
    delivered = price * d + (d + 1) / 8
    assert (
        sp.expand(
            delivered
            - initial
            - ((price + sp.Rational(1, 8)) * (d - a - 1) + sp.Rational(1, 4))
        )
        == 0
    )


def test_scalar_obstruction_and_moment():
    chi, upper, lower, f, J = sp.symbols("chi upper lower f J", real=True)
    a = sp.Matrix(list(map(sp.Rational, DATA["probes"]["forward_change"])))
    c = sp.Matrix(list(map(sp.Rational, DATA["probes"]["quadrature_change"])))
    vals = sp.Matrix([J, J + upper, J + lower + f])
    assert sp.simplify(2 * a.dot(vals)) == lower + f
    assert sp.simplify((4 * a - 8 * c).dot(vals)) == lower + f - upper
    for r in DATA["contacts"]:
        cost = sp.Rational(r["move_change"])
        levels = sp.Matrix([0, chi, chi + cost])
        assert sp.simplify(4 * a.dot(levels) - 8 * c.dot(levels)) == cost
    # In either case, a common scalar mismatch cannot cancel the price
    # difference between opposite bridge roles.
    assert sum(F(r["move_change"]) for r in DATA["contacts"]) == 0


def test_paired_distribution_and_correlated_subspace():
    # Sum all nine joint alternatives, using the twin order frequencies.
    for weights, target in zip(
        [(10, 1, 5), (2, 1, 13)], DATA["probes"]["paired_variances"]
    ):
        bills = [
            (F(a * b, 256), F(int(j == 2) - int(i == 2), 4))
            for i, a in enumerate(weights)
            for j, b in enumerate(weights)
        ]
        assert sum(p * x for p, x in bills) == 0
        assert sum(p * x * x for p, x in bills) == F(target)
    # Solve independently in the signed three-order basis. No initial
    # product assumption is made for the matched input subspace.
    j = (
        sp.Matrix(
            [[0, sp.sqrt(2), sp.sqrt(2)], [sp.sqrt(2), 1, -1], [sp.sqrt(2), -1, 1]]
        )
        / 2
    )
    U = sp.kronecker_product(j, j)
    price = sp.diag(0, 0, 1)
    W = sp.kronecker_product(sp.eye(3), price) - sp.kronecker_product(price, sp.eye(3))
    joint = W.col_join(W * U)
    assert joint.rank() == 7
    assert all(U * x == x for x in joint.nullspace())
