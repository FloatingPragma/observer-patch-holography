"""Exercise the interval endpoints and compute all matrix moments by direct face products."""

import json
from fractions import Fraction as F

import pytest
import sympy as sy

from . import rail_layers as rl
from .rail_collar import rail_flux, rail_glue


def test_interval():
    data = rl.read("rail_layers")
    assert json.loads(json.dumps(rl.make())) == data
    assert data["signs_forced"] == 196
    assert F(data["largest_absolute_error"]) < F(128, 10**6)
    assert F(data["largest_radius"]) < F(287, 10**6)
    with pytest.raises(ValueError, match="pivot"):
        rl.positive(sy.Matrix([[1, 2], [2, 1]]))


def test_direct_moments():
    cap = rl.read("rail_caps")
    g = rail_flux.Chart(rail_glue.inputs()[3])
    e = [tuple(cap["ordered_edges"][j]) for j in rl.ACTIVE]
    for d in map(tuple, cap["ordered_edges"]):
        g.face(*d)
        g.face(*d[::-1])
    for _ in range(4):
        for i in range(len(g.area)):
            for a, b in g.boundary[i]:
                g.face(b, a)
    assert len(g.area) == 164
    weights = sy.diag(*(sy.Rational(1, 9 * w) for w in g.area))
    boundary = sorted({tuple(sorted(d)) for face in g.boundary for d in face})
    C = sy.zeros(len(g.area), len(boundary))
    for i, face in enumerate(g.boundary):
        for d in face:
            C[i, boundary.index(tuple(sorted(d)))] = 1 if d[0] < d[1] else -1
    source = sy.Matrix.hstack(
        *[
            C[:, boundary.index(tuple(sorted(d)))] * (1 if d[0] < d[1] else -1)
            for d in e
        ]
    )
    v = source
    transfer = sy.SparseMatrix(sy.eye(len(g.area)) - C * C.T * weights / 2)
    idx = list(rl.ACTIVE)
    lags = [rl.decode(m)[idx, idx] for m in cap["responses"]]
    for f, key in [("rail_layers", "eighth_direct"), ("rail_ninth", "ninth_direct")]:
        lags.append(rl.decode(rl.read(f)[key])[idx, idx])
    for target in rl.powers(lags):
        assert target == 54 * source.T * weights * v
        v = transfer * v


def test_extremal_order():
    c = rl.read("rail_caps")
    idx = list(rl.ACTIVE)
    K = [rl.decode(z)[idx, idx] for z in c["responses"]]
    pred, rad, W, Z, _ = rl.infer(K)
    for sign in (-1, 1):
        p = K + [pred + sign * rad]
        m = rl.powers(p)
        V = rl.hankel(m[1:])
        G = rl.hankel(m[:-1])
        endpoint = V - G / 3 if sign == -1 else G - V
        assert endpoint.to_DM().rank() == 27
    assert rl.propagate(Z, W, 8) == K + [pred]
    with pytest.raises(ValueError, match="seven"):
        rl.infer(p)
