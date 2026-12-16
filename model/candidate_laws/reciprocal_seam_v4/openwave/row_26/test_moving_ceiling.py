"""Check the complete exterior separately, without conditioning an earlier cut."""

import json
from math import log
from pathlib import Path

import numpy as np
import pytest

from . import moving_ceiling as m
from . import probe_guide as g
from ..row_23 import neutral_balance as n


def test_three_registered_schedules():
    for sheet in g.registration().values():
        sector, calendar, launch, _ = g.open_guide(sheet, (), (), field=0)
        assert list(map(sorted, calendar)) == [
            [(2, 3), (4, 5)],
            [(1, 2), (3, 4), (5, 6)],
        ]
        for gate, want in zip(g.gates(sector), [n.B, n.A], strict=True):
            got = launch.T @ g.advance(gate, launch)
            np.testing.assert_allclose(got, want, atol=2e-15, rtol=0)


def test_unmonitored_cuts_and_sharp_first_word():
    x = m.table(1, 1, -1)
    word = np.array(n.WORDS)
    outside = word[:, [0, 1, 4, 5]]
    same = np.all(outside[:, None] == outside, axis=2)
    np.testing.assert_array_equal(x * same, n.ID)
    for gate in [n.ID, n.B, n.A]:
        x = gate @ x @ gate.conj().T
        for e in n.basis([0, 1, 4, 5]):
            assert np.trace(e @ (x - n.ID)) == 0
        np.testing.assert_array_equal(x.diagonal(), np.ones(20))
    assert not np.array_equal(x, m.table(1, 1, -1))
    x = n.B @ x @ n.B.conj().T
    assert np.trace(n.P[0] @ (x - n.ID)) == -1
    assert np.trace(n.P[4] @ (x - n.ID)) == 1


def test_exchange_reconstruction_and_controls():
    for t, a, b in [(0, 0, 0), (1, 1, -1), (0.5, 0.25, -0.5), (1, 0, 0)]:
        x = m.table(t, a, b)
        read = m.read(x)
        assert read["ordered_exchange"] == pytest.approx(4.8 - (a + b) / 5)
        assert read["product_plus_1"] == pytest.approx(0.5 + t / 5)
        assert read["odd23_0"] == pytest.approx(0.3 - a / 10)
        assert read["odd45_0"] == pytest.approx(0.3 - b / 10)
        w = np.linalg.eigvalsh(x)
        assert w.min() > -2e-14 and w.sum() == pytest.approx(20)
        assert m.predict(t, a, b) == pytest.approx(
            sum(z * log(z) / 20 for z in w if z > 1e-13)
        )
    r = m.report()
    assert r["entropy_drop_nats"] == pytest.approx(1.4 * log(2))
    stored = json.loads(Path(m.__file__).with_suffix(".json").read_text())
    assert stored.pop("entropy_drop_nats") == pytest.approx(r.pop("entropy_drop_nats"))
    assert stored == r
