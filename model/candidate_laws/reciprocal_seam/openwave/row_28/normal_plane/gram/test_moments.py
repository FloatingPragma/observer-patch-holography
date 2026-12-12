"""Verify moment factorization without using the propagation movie."""

import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.normal_plane.gram import (
    moments as m,
)


def test_moments():
    assert m.record() == json.loads((m.read.HERE / "moments.json").read_bytes())
    _, _, n, _, g, _, _, _, _ = m.read.pilot.geometry()
    # Paths of length at most three from each source suffice.
    G = sp.MutableSparseMatrix(
        len(n), len(n), {(i, j): v for i, row in enumerate(g) for j, v in row.items()}
    )
    k = sp.MutableSparseMatrix(
        len(n), len(n), {(i, i): sp.Rational(2, 3 * v) for i, v in enumerate(n)}
    )
    raw = json.loads(m.read.FILE.read_bytes())
    u = G[:, raw["faces"]]
    v = 2 * u - G * (k * u)
    A = u.T * k * u
    B = u.T * k * v
    C = v.T * k * v - A
    y = [sp.Matrix(r).applyfunc(sp.Rational) for r in raw["signed_sums"]]
    assert [p - q for p, q in zip(y, y[1:])] == [A, B, C]
    assert (u.row_join(v)).rank() == 6
    assert m.block(A, B, C) == (u.row_join(v)).T * k * (u.row_join(v))


def test_closed_control():
    a = sp.eye(3)
    b = sp.diag(sp.Rational(5, 4), sp.Rational(4, 3), sp.Rational(3, 2))
    c = b * b - a
    assert m.block(a, b, c).rank() == 3
    assert m.read.prediction(a, b.T * b) == c.T * c
    assert m.block(a, b, c + a).is_positive_definite
