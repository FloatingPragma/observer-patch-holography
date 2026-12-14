"""Ordinary delivery and endpoint occupation are checked before the motion test."""

import numpy as np
import pytest

from ... import cell
from . import cable, clocks, frequency, routing, spin, transfer, visit


def test_same_charge_different_contact():
    clock = clocks.sample()
    result = transfer.sample(clock)
    assert len(result["rows"]) == 4
    for pair in result["rows"]:
        a, b = pair["prediction"], pair["observed"]
        f, h = a["source"], a["destination"]
        assert b["flux"][-1] == [[f, 2, 1, h], [f, 2, 1, h+3]]
        assert b["before"]["exchange"] == pytest.approx(b["after"]["exchange"], abs=1e-14)
        lo, hi = b["switch_interval"]
        assert lo <= b["switch"] <= hi
        x, start = visit.prepare(f)
        _, end = visit.prepare(h)
        m, u, _ = cable.block(5, h, 1, 1)
        energy = np.vdot(x, m @ x).real
        assert abs(energy-start["energy"]-b["switch"]) < 1e-12
        assert b["excess"][0] <= energy-end["energy"] <= b["excess"][1]
        for target, row in zip(a["rows"], b["rows"], strict=True):
            low, high = row["interval"]
            p, e = target["tip"], target["error"]
            assert low < p-e <= row["tip"] <= p+e < high
            standalone = np.linalg.matrix_power(u, row["wait"]) @ x
            assert abs(abs(standalone[1])**2-row["tip"]) < 1e-12
            if row["wait"] == 2:
                assert not low <= row["dephased"] <= high
                if f != h:
                    assert b["excess"][0] > .0004
                    for other in (a["frozen"], a["reset"]):
                        assert other+e < low or other-e > high
                else:
                    assert b["switch"] == 0
                    assert low < a["frozen"] < high


@pytest.mark.parametrize("f", frequency.FIELDS)
def test_orbits(f):
    rows = routing.census(f)
    assert len(rows) == 72
    assert len({r["word"] for r in rows}) == 32
    for row in rows:
        for name, bill, side in (("word", "before", "incoming"), ("other", "after", "outgoing")):
            w = row[name]
            assert row[side] == [f+3*w[1], -3-f+3*w[3]]
            assert row[bill] == (6*f+9)*(w[1]-w[3])
    with pytest.raises(ValueError, match="stock count"):
        routing.cycle(f, (0, 0, 0, 0, 1), (0, 1, 0, 0, 0))


@pytest.mark.parametrize("label", cell.LABELS)
def test_physical_blocks(label):
    for f in (0, -1, 1):
        r = cable.certify(label, f)
        assert r["residual"] < 1e-12
        assert r["double_error"] == pytest.approx(2*cable.RATE)
        assert r["double_phase_error"] == pytest.approx(np.sqrt(2))
        u = cable.single(label, f, t=3)
        np.testing.assert_allclose(u[:2, :2].conj().T, u[2:, 2:], atol=1e-13)
    for t in (1, 3):
        v = visit.pair_rotation(t)
        assert abs(v[-1, -1]-np.linalg.det(v[1:3, 1:3])) < 1e-12
        np.testing.assert_allclose(v.conj().T @ v, np.eye(4), atol=1e-13)


def test_full_reference():
    for t in (1, 2, 27):
        active, error = cable.reference(t)
        assert error < 1e-12
        for edge in cell.CELL_SEAMS:
            for e in (edge, edge[::-1]):
                np.testing.assert_allclose(active, cell.route(t, e), rtol=0, atol=1e-12)
    panel = cable.panel()
    assert panel["records"] == 904320
    assert panel["joint"]["rank"] == [9, 10, 12]
    assert max(panel[k] for k in ("residual", "unfiltered", "leak")) < 5e-12
    assert panel["refused"] > 0 and panel["missed"] > 0
    assert abs(sum(panel[k] for k in ("success", "refused", "missed"))-1) < 1e-12


@pytest.mark.parametrize("f", frequency.FIELDS)
def test_spin(f):
    assert spin.contact_check(f) < 1e-12
    for r in spin.audit(f)["rows"]:
        assert abs(r["arrival"]-.5)+abs(r["first_sign"]-.25) < 1e-12
        assert abs(r["full_turn"]+1)+abs(r["half_turn"]+.5) < 1e-12
        a, b = np.array(r["transverse"])
        assert min(abs(a)) > .3 and max(abs(a+b)) < 1e-12
        assert abs(r["exchange"]-1)+r["ordinary"] < 1e-11
