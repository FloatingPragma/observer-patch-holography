"""Check the remote records with backwards columns and the free rates via v4."""

from collections import defaultdict
from fractions import Fraction as F
import json

import numpy as np

from ...dynamics import Sector
from . import pulse_gap as pg


def test_balanced_fields_and_blind_columns():
    graph, taps, field = pg.survey()
    divergence = defaultdict(int)
    for (a, b), v in field.items():
        divergence[a] += v
        divergence[b] -= v
    data = json.loads(pg.rf.OUT.with_name("settled_bc.json").read_text())
    assert [divergence.pop(a) for a in data["guide"]] == data["settled_charge"]
    assert divergence == {1597177765: 1}
    for a, b, m in pg.CYCLES:
        for u, v in graph.boundary[graph.face(a, b)]:
            divergence[u] += m
            divergence[v] -= m
    assert all(v == int(a == 1597177765) for a, v in divergence.items())
    # Independent pullback of the three tap histories on a unit change.
    for tap, change, later in zip(
        taps, [-1, 0, 0], [F(-3791, 4374), F(-71, 7290), F(31, 486)], strict=True
    ):
        col = [
            sum(w * r.get(graph.face(a, b), 0) for a, b, w in pg.CYCLES)
            for r in graph.series(tap, 3)
        ]
        assert col == [change] * 3 + [later]


def test_held_free_readout_and_pulse():
    rows = pg.report()
    saved = json.loads(pg.OUT.read_text())
    assert [r["E"] for r in rows] == [0, -1, -3]
    bc = pg.survey()[1][0]
    for r, s in zip(rows, saved, strict=True):
        e = r["E"]
        free = r.pop("free")
        assert free.keys() == s["free"].keys()
        np.testing.assert_allclose(
            list(free.values()), list(s.pop("free").values()), rtol=0, atol=2e-12
        )
        assert r == s
        assert r["work"] == "101/5832" and r["corrected"] == "1/72"
        assert r["Q2_difference"] == "-1/6"
        assert r["P"] == ["0", "1/3", "119/162"]
        assert r["Q"] == ["0", "-1/18", "-5/18"]
        sector = Sector([bc], dict(zip(bc, (5, 4), strict=True)), [e])
        assert sector.fluxes == ((e,), (e + 3,))
        v = sector.evolve(1)
        signs = np.vdot(v, v[sector.swaps[0]]).real
        gap = np.ptp(np.linalg.eigvalsh(sector.hamiltonian))
        np.testing.assert_allclose(
            [free["hop"], free["odd"], free["gap"]],
            [abs(v[1]) ** 2, (1 - signs) / 2, gap],
            rtol=0,
            atol=1e-12,
        )
    first, second, mirror = map(pg.contact, (0, -1, -3))
    assert first["hop"] == mirror["hop"] and first["odd"] < 0.48 < 0.52 < mirror["odd"]
    assert first["gap"] - second["gap"] > 0.00196
