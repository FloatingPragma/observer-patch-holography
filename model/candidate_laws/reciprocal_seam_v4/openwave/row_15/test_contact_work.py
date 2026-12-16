"""Independent port calculations for the companion reconnection."""

import json
from math import asin, hypot

import numpy as np
import pytest

from ...dynamics import CHARGE_THIRDS, Sector
from . import contact_work as cw


def test_particle_calibration_and_native_receipts():
    source, native, balance = cw.inputs()
    data = cw.report()
    saved = json.loads(cw.OUT.read_text())
    assert data["inputs"] == saved["inputs"]
    assert data["holders"] == saved["holders"] == [1557806850, 1557806862]
    # Use only the first star, with D-L values 0 and -1.
    rows = source["trials"][:2]
    assert [row["bias"] for row in rows] == [0, 1]
    assert all(row["homes"][:2] == [1597177738, 1597177739] for row in rows)
    ratios = []
    for row in rows:
        p = row["hop"]
        ratios.append((0.5 - row["odd"]) / p)
        scale = hypot(1, ratios[-1])
        g = asin(scale * np.sqrt(p)) / scale
        assert abs(g - data["exchange"]) < 1e-13
        assert abs(g - saved["exchange"]) < 1e-13
    k = (ratios[0] - ratios[1]) * g
    assert abs(k - data["work_unit"]) < 1e-13 and abs(k - saved["work_unit"]) < 1e-13
    for i, arm in enumerate(("N", "P")):
        expected = saved["trials"][arm]
        got = data["trials"][arm]
        for key in ("held_positive", "net", "held_square_change"):
            assert abs(expected[key] - got[key]) < 1e-12
        for entry, control in zip(got["channels"], expected["channels"], strict=True):
            assert entry == pytest.approx(control, rel=0, abs=1e-12)
            j = (1, 0, -3).index(entry["charge"])
            actual = native["stops"][2]["restored"][j][i] / native["unit"]
            assert abs(entry["hop"] - actual) < 3e-9
        # Odd on edge 8 before C, and the change of squared cut through C.
        prior = balance["delayed"][0][2]["odd"][1][i] / balance["unit"]
        assert abs(prior - sum(x["marked_odd"] for x in got["channels"])) < 3e-9
        assert abs(got["net"] - k * got["held_square_change"] / 4) < 1e-9


@pytest.mark.parametrize("side,last", [("N", 4), ("P", 5)])
def test_registered_exchange_on_every_unequal_pair(side, last):
    data = json.loads(cw.OUT.read_text())
    a, b = data["holders"]
    for first in range(1, 6):
        if first == last:
            continue
        q_left, q_right = CHARGE_THIRDS[first], CHARGE_THIRDS[last]
        assert (q_left + q_right == -2) == (side == "P" and first <= 3)
        row = next(
            x
            for x in data["trials"][side]["channels"]
            if x["pair_sum"] == q_left + q_right
        )
        f = row["frequency"]
        sector = Sector([(a, b)], {a: first, b: last}, [-q_right])
        assert sector.fluxes == ((-q_right,), (-q_left,))
        v = sector.evolve(1)
        rho = f * np.outer(v, v.conj())
        odd = (np.eye(2) - np.eye(2)[sector.swaps[0]]) / 2
        assert abs(rho[1, 1] - row["hop"]) < 1e-13
        assert abs(np.trace(odd @ rho) - row["odd"]) < 1e-13
        erased = np.diag(np.diag(rho))
        assert abs(np.trace(odd @ erased) - row["marked_odd"]) < 1e-13
        assert (
            abs(2 * data["exchange"] * (row["marked_odd"] - row["odd"]) - row["field"])
            < 1e-13
        )
        if q_left + q_right == -2:
            assert row["odd"] - row["marked_odd"] > 0.0215
            assert -0.03381 < row["field"] < -0.03380


def test_signed_control_without_flag():
    _, native, balance = cw.inputs()
    expected = json.loads(cw.OUT.read_text())["signed"]
    assert cw.report()["signed"] == pytest.approx(expected, abs=1e-13, rel=0)
    unit = balance["unit"]
    assert native["terminal_L"][0][2] == native["terminal_L"][0][3]
    n, p, plus, ip, im = balance["delayed"][0][2]["odd"][1]
    assert abs((ip - im) / unit - expected["plus_i_minus_i"]) < 3e-9
    assert abs((2 * plus - n - p) / unit - expected["plus_minus_before"]) < 3e-9
    # Check terminal off-diagonal directly with the native upper/lower block.
    s = Sector([(0, 1)], {0: 4, 1: 5}, [3])
    u = np.column_stack([s.evolve(1, v) for v in np.eye(2)])
    x = -expected["plus_minus_before"] + 1j * expected["plus_i_minus_i"]
    assert abs(u[0, 1].conjugate() * u[0, 0] * x - expected["lower_overlap"]) < 1e-13
    odd = (np.eye(2) - np.eye(2)[s.swaps[0]]) / 2
    z = 2 * x * (u.conj().T @ odd @ u)[1, 0]
    assert abs(z.real - expected["plus_minus_after"]) < 1e-13
    assert abs(z.imag + expected["plus_i_minus_i"]) < 1e-13
