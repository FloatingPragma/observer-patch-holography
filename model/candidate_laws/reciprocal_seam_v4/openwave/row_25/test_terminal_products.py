"""Independent controls for the coincidence detector on opposite ends of the tail."""

from collections import Counter
import json
from math import hypot, pi, sin

import numpy as np
import pytest

from . import terminal_products as t


def test_terminal_rates_and_stock_obstruction():
    saved = json.loads(t.OUT.read_text())
    fresh = t.report()
    for key in ("manifest", "holders", "N", "P"):
        assert saved[key] == json.loads(json.dumps(fresh[key]))
    assert saved["holders"][:2] == [1557806156, 1557806145]
    assert saved["holders"][-2:] == [1557806850, 1557806862]
    g = pi / 4
    w = hypot(g, 9 / 216)
    p = (g * sin(w) / w) ** 2
    assert len(saved["rows"]) == 4
    for record, actual in zip(saved["rows"], fresh["rows"], strict=True):
        u, v = record["companion"], record["donor"]
        assert (u, v) == (actual["companion"], actual["donor"])
        need = Counter(t.P + (t.L, t.U))
        missing = need - Counter(t.N + (u, v, 0))
        assert missing == Counter({t.U: 2 - bool(u) - bool(v)})
        targets = dict(
            charge=p, P_L=p * bool(u), L_U=p * bool(v) / 2, P_L_U=p * bool(u and v) / 2
        )
        for orientation in ("direct", "reflected"):
            assert record[orientation] == pytest.approx(targets, abs=1e-13, rel=0)
            assert actual[orientation] == pytest.approx(targets, abs=1e-13, rel=0)


def test_transfer_energy_and_charge_blindness():
    _, names = t.path()
    g = pi / 4
    for role in (names, names[::-1]):
        edge = role[-2:]
        vacancy = t.Sector([edge], {edge[0]: t.L, edge[1]: 0}, [0])
        upper = t.Sector([edge], {edge[0]: t.L, edge[1]: t.U}, [0])
        assert upper.fluxes == vacancy.fluxes == ((0,), (3,))
        assert upper.exterior == vacancy.exterior
        for n in (1, 2, 5):
            v = upper.evolve(n)
            np.testing.assert_allclose(v, vacancy.evolve(n), atol=1e-13, rtol=0)
            odd = (1 - np.vdot(v, v[upper.swaps[0]]).real) / 2
            assert abs(abs(v[1]) ** 2 / 12 + 2 * g * (odd - 0.5)) < 1e-13
        start = (t.U, 0) + t.N + (t.U,)
        branches = list(t.visit(role, start, 10))
        assert branches[0][0] == start
        assert branches[1][0][2:] == t.N[:-1] + (t.U, t.L)
        assert sum(p for _, p in branches) == pytest.approx(1, abs=1e-13, rel=0)
        # Both cuts on the extra arm agree on every branch.
        for word, _ in branches:
            for result, _ in t.visit(role, word, 0):
                assert [t.Q[k] for k in result] == [t.Q[k] for k in word]
