"""Direct two-copy and clock checks, including probes blind to a changed label."""

import json
import numpy as np
import pytest

from . import low_return as m

PHASE = np.exp(2j * np.pi * np.arange(3) / 3)


def odd(j, z):
    x = np.array([1, z]) / np.sqrt(2)
    ref = np.pad(x, (0, j.shape[0] - 2))
    pair = np.einsum("ir,j->ijr", j @ x, ref)
    return np.linalg.norm((pair - pair.swapaxes(0, 1)) / 2) ** 2


def test_sign_identity_and_blind_control():
    rng = np.random.default_rng(127)
    a = rng.normal(size=(20, 2)) + 1j * rng.normal(size=(20, 2))
    j = np.linalg.qr(a)[0].reshape(5, 4, 2)
    h = (j[0, :, 0] + j[1, :, 1]) / 2
    diff = j - np.einsum("ik,r->irk", np.eye(5, 2), h)
    p = np.mean([odd(j, z) for z in PHASE])
    cost = (
        np.linalg.norm(diff) ** 2
        + np.linalg.norm(j[2:]) ** 2
        + np.linalg.norm(j[0, :, 0] - j[1, :, 1]) ** 2 / 2
    )
    assert abs(8 * p - cost) < 1e-13
    # Swap the two low lines. Both antipodal real probes miss this.
    exchange = np.array([[0, 1], [1, 0]])[:, None, :]
    assert max(odd(exchange, z) for z in [1, -1]) < 1e-20
    assert np.isclose(np.mean([odd(exchange, z) for z in PHASE]), 0.25)


def test_clock_controls_and_budgets():
    live = m.run()
    ref = json.loads((m.HERE / "low_return.json").read_bytes())
    assert live["sha256"] == ref["sha256"] and live["manifest"] == ref["manifest"]
    for name in "NP":
        r = live[name]
        for key, x in r.items():
            assert ref[name][key] == pytest.approx(x, abs=1e-13, rel=0)
        for n, f in zip(r["sweeps"], r["odd"], strict=True):
            j = np.diag([1, np.exp(-1j * n * r["relative_phase"])])[:, None, :]
            assert abs(f - np.mean([odd(j, z) for z in PHASE])) < 1e-13
            if n == 135:
                assert f + 2e-4 + 136 * 1e-7 / 4 < m.ODD
            if n in (1, 136):
                assert f - 2e-4 - 136 * 1e-7 / 4 > 0.006
        assert min(r["unread_split_odd"]) - 0.0002 > 0.226
        assert r["price_change_cap"] < 0.047
        assert r["gap_cap"] < 0.060 and r["tag_floor"] > 0.122
        assert r["local_loss_bound"] < (0.050 if name == "N" else 0.012)
        assert r["min_odd_for_any_cut"] >= 0.148 and r["min_odd_for_gap"] > 0.241
    assert 10.30 > 13.30 - 3.005 and 9.67 > 12.79 - 3.123


def test_two_record_motion_and_price():
    live = m.run()
    moves = json.loads((m.HERE / "whole_move.json").read_bytes())
    for name, single, either in [("N", 0.0058, 0.003293), ("P", 0.0035, 0.001073)]:
        r = live[name]
        t = r["fixed_ends_either_direction"]
        combined = np.zeros((2, 2), dtype=complex)
        for outcome in moves[name]:
            a, b, x, y = np.array(outcome["fixed_ends"]) / 1e9
            upper = x - (a + b) / 2 + 1j * ((a + b) / 2 - y)
            matrix = [[a, upper], [upper.conjugate(), b]]
            assert np.linalg.eigvalsh(matrix)[0] - 2e-5 > single
            combined += matrix
        assert np.linalg.eigvalsh(combined)[0] - 4e-5 > t > 2 * single
        assert r["disturbed_either_direction"] > either

        # Worst tilt for a rank-one effect in a two-dimensional example.
        loss = r["low_loss_bound"]
        launch = np.sqrt([1 - loss, loss])
        for floor in (t, 2 * single):
            click = np.sqrt([floor, 1 - floor]) * [1, -1]
            assert m.retained(floor, loss) == pytest.approx((click @ launch) ** 2)
            assert m.retained(floor, 2 * floor) == 0

    assert live["N"]["stationary_ceiling"] == pytest.approx(3_109_924 / 1e6)
    assert live["P"]["stationary_floor"] - live["N"]["stationary_ceiling"] > 0.013
    assert 3_069 * 996 + 13_300 * 4 < (3_123 - 13) * 1000
