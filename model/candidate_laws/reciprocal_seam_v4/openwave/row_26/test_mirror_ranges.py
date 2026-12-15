"""Independent terminal swap prices, geometric rank obstruction, finite controls."""

import json

import numpy as np
import sympy as s
from model.candidate_laws.reciprocal_seam.particles.standard_model.gauge_mass_constraints import (
    port_service,
)

from . import mirror_ranges as m
from .test_triangle_area import guide_pairs


def test_all_stops_and_pairs():
    data = json.loads(m.OUT.read_bytes())
    assert m.report() == data
    pair = m.t.pair
    v, g, ps = pair.panel()
    a, b = pair.step(ps[1::2]), pair.step(ps[::2])
    (_, _), (z, _), _ = m.t.ensembles()
    x = g.inv() * v.T * z
    for k, (i, j) in enumerate(m.PAIRS):
        odd = g.inv() * v.T * (v - pair.swap(v, i, j)) / 2
        for name, n in (("balanced", 17), ("nearby", 9)):
            rho = (s.eye(5) + (n - 5) * x * x.T * g / 48) / n
            for turn in (a, b):
                assert pair.canon(turn * rho - rho * turn) == s.zeros(5)
            assert s.trace(odd * rho) == 1 - 2 * s.Rational(data[name]["equal"][k])
    assert data["holders"] == pair.six_radii.chart()["holders"]


def test_rank_and_one_arm_controls():
    u, v = s.symbols("u v")  # Ordinary and mirror squared ranges
    mirror = s.eye(6)[:, ::-1]
    eye = s.eye(6)
    d = u * (s.ones(6) - eye) + (v - u) * mirror
    h = eye - s.ones(6) / 6
    anti = (eye - mirror) / 2
    sym = h - anti
    assert -h * d * h / 2 == v / 2 * anti + (u - v / 2) * sym
    assert anti * sym == s.zeros(6) and anti.rank() == 3 and sym.rank() == 2
    data = m.report()
    for name in ("balanced", "nearby"):
        a = data[name]
        offset = s.Rational(a["flat_offset"])
        r2 = s.Rational(a["flat_radius_squared"])
        y = s.eye(3).col_join(-s.eye(3)[::-1, :])
        assert r2 > 0
        for (i, j), e in zip(m.PAIRS, a["equal"], strict=True):
            w = y[i, :] - y[j, :]
            assert r2 * w.dot(w) == 1 - 2 * s.Rational(e) + offset
    # Only the equalities may vary, and they may vary independently.
    err = s.Rational(1, 200)
    assert s.Rational(1, 9) - err > 5 * err
    assert s.Rational(4, 51) > 10 * err


def test_fixed_curvature_gram_and_port_calibration():
    x, y = s.symbols("x y")
    mtx = s.eye(6)[:, ::-1]
    g = (1 - x) * s.eye(6) + (y - x) * mtx + x * s.ones(6)
    z = s.Symbol("z")
    assert (
        s.expand(
            g.charpoly(z).as_expr()
            - (z - 1 + y) ** 3 * (z - 1 - y + 2 * x) ** 2 * (z - 1 - y - 4 * x)
        )
        == 0
    )
    assert tuple(guide_pairs()) == m.PORTS
    pp = np.array(port_service())[:4, :3, :3]
    response = np.einsum("ijk,lkj->il", pp, pp - pp.conj())
    u = np.array([[1, 0], [0, 1], [0, -1], [-1, 0]])
    gram = np.array([[1, 1 / np.sqrt(5)], [1 / np.sqrt(5), 1]])
    np.testing.assert_allclose(response, u @ gram @ u.T, atol=2e-13, rtol=0)
    p = m.signed_ports()
    assert p["rank"] == 2 and p["areas_squared"] == ["0", "1/5", "1/5", "1/20"]
