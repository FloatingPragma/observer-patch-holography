"""Replay both physical directions from the enrolled tree generators."""

import json
from math import hypot, pi, sin
import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ..row_26 import probe_guide as g
from . import visitor_balance
from . import visitor_flight as v


def native(reverse, reads=()):
    sheet = g.registration()["1235"]
    sides = (5, 2) if reverse else (2, 5)
    s, calendar, u, pos = g.open_guide(sheet, sides, (1, 0), field=0)
    names = dict(zip("123456", sheet[0][::-1] if reverse else sheet[0], strict=True))
    names.update(L=sheet[1][sides[0], 0][0], R=sheet[1][sides[1], 0][0])
    edges = [set(e) for e in s.edges]

    def ix(edge):
        return edges.index({names[k] for k in edge})

    assert len(calendar) == 3
    for j, layer in enumerate(s.layers):
        assert sorted(layer) == sorted(ix(e) for e in v.pairs(j + 1))
    assert names["L"] == [1370901771, 1370901769][int(reverse)]
    balance = json.loads(visitor_balance.OUT.read_text())["entries"]["1235"][
        str(sides[0])
    ]
    assert balance["path"][0] == names["L"] and balance["flux"]["1"] == [1, 2, 3]
    assert (
        s.exterior[s.owners.index(names["L"])] == 1 and sum(map(abs, s.exterior)) == 1
    )
    hit = pos[:, -1] == 1
    electric = np.array(s.fluxes)
    propagators = [csr_matrix(-1j * s._generator(layer)) for layer in s.layers]
    paths = [u]
    for t in range(1, 14):
        paths = [expm_multiply(propagators[(t - 1) % 3], x) for x in paths]
        for link, at in reads:
            if at == t:
                bit = electric[:, ix(link)] != 0
                paths = [
                    x * mask[:, None]
                    for x in paths
                    for mask in [bit, ~bit]
                    if np.any(x[mask])
                ]
        e = sum(x[hit].conj().T @ x[hit] for x in paths)
        for x in paths:
            x[hit] = 0
        if t in (7, 10, 13):
            yield e
        else:
            assert np.max(abs(e)) < 1e-14


def test_three_arrivals():
    old = json.loads(v.OUT.read_text())
    data = v.report()
    launches = v.sources()
    assert old["routes_10"] == data["routes_10"]
    for key, row in data["marked_10"].items():
        assert row == pytest.approx(old["marked_10"][key], abs=1e-13, rel=0)
    g0 = pi / 4
    w = hypot(g0, 1 / 216)
    p = (g0 * sin(w) / w) ** 2
    for side in (0, 1):
        for stop, e in zip((7, 10, 13), native(side), strict=True):
            if stop == 7:
                np.testing.assert_allclose(
                    e, p**5 * (1 - p) * v.m.n.ID, rtol=0, atol=1e-13
                )
            for key, x in launches.items():
                measured = np.vdot(e, x).real
                for row in (old, data):
                    assert (
                        abs(measured - row["first_hit"][str(stop)][key][side]) < 1e-13
                    )
        for reads, key in ((v.READ, "56 45 34 23 L2"), (v.READ[3:4], "23")):
            run = native(side, reads)
            next(run)
            e = next(run)
            assert (
                abs(np.vdot(e, launches["moving"]).real - old["marked_10"][key][side])
                < 1e-13
            )
            if len(reads) == 5:
                np.testing.assert_allclose(
                    e, 0.0273430218174523 * v.m.n.ID, atol=1e-13, rtol=0
                )


def test_order_and_contrasts():
    paths = v.paths(10)
    # Order by decreasing positions using the route itself, not ASCII order.
    paths.sort(key=lambda p: tuple("L23456R".index(i) for i in p), reverse=True)
    assert len(paths) == 6 and len(v.paths(7)) == 1
    for t in range(1, 10):
        pos = ["L23456R".index(p[t]) for p in paths]
        assert pos == sorted(pos, reverse=True)
    for i, (e, t) in enumerate(v.READ):
        assert [v.bit(p, e, t) for p in paths] == [True] * (i + 1) + [False] * (5 - i)
    rates = json.loads(v.OUT.read_text())["marked_10"]
    assert rates["23"][0] - rates["23"][1] < -1.5e-5
    assert all(abs(a - b) > 1.5e-5 for k, (a, b) in rates.items() if len(k.split()) < 5)


def test_calibration_and_mirrored_arms():
    assert np.array_equal(v.REV @ v.m.cross(3, 6) @ v.REV, v.m.cross(8, 9))
    for d in v.ep.differences().values():
        assert np.array_equal(v.REV @ d @ v.REV, d)
    row = json.loads(v.OUT.read_text())["first_hit"]
    r = v.paths(10)
    e = v.effect(r, list(map(v.column, r)))
    for t, a, b in [(1, 1, -1), (0.5, -0.61, 0.22), (-0.5, 0.23, 0.04)]:
        x = v.m.table(t, a, b)
        signs = v.m.read(x)
        f, h = v.both(e, x / 20)
        assert f - h == pytest.approx(
            (signs["odd45_0"] - signs["odd23_0"]) * 0.013020506098397, abs=1e-13
        )
    for side in (0, 1):

        def limits(k):
            lo, hi = [row[str(j)][k][side] for j in (10, 13)]
            first = row["7"][k][side]
            eps = 0.00005
            return np.array([(a - eps) / (first + eps) for a in (lo, hi)]), np.array(
                [(a + eps) / (first - eps) for a in (lo, hi)]
            )

        a, b = limits("moving")
        c, d = limits("uniform")
        assert np.any(a > d) and np.any(c > b)
