"""Independent two-order checks, sign, clock and the cost of a persistent receipt."""

import json
from itertools import product
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import outward_work as w

DATA = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())
SOURCE = json.loads(Path(w.o.__file__).with_suffix(".json").read_bytes())


def test_replay():
    new = w.report()
    for arm in "NP":
        rows = new.pop(arm)
        assert rows.keys() == DATA[arm].keys()
        for name, record in rows.items():
            np.testing.assert_allclose(record, DATA[arm][name], atol=5, rtol=0)
    assert json.loads(json.dumps(new)) == {
        k: v for k, v in DATA.items() if k not in ("N", "P")
    }


def test_visit_as_operator_on_both_charge_orders():
    g, chi, _ = w.calibrate()
    assert abs(g - pi / 4) < 1e-12 and abs(chi - 1 / 108) < 1e-12
    q = w.o.c.guide.v5.Q
    odd = np.array([[1, -1], [-1, 1]]) / 2
    for a, b in product(range(1, 6), repeat=2):
        if a == b:
            continue
        u = np.diag([q[b] ** 2, q[a] ** 2])
        h = 2 * g * odd + chi * u
        turn = expm(-1j * h)
        for idle in (0, 0.5, 1, 1.2):
            change = h - idle * chi * u
            net = change - turn.conj().T @ change @ turn
            np.testing.assert_allclose(
                net, idle * chi * (turn.conj().T @ u @ turn - u), rtol=0, atol=1e-14
            )
        # Closeness of sharp frequencies alone does not fix odd.
        for sign in (-1, 1):
            v = np.array([1, sign]) / sqrt(2)
            assert abs(v @ odd @ v - (1 - sign) / 2) < 1e-15


def test_two_meters_and_phase_control():
    assert DATA["homes"] == SOURCE["homes"] and DATA["unit"] == SOURCE["unit"]
    for arm, delta, initial in (("N", 1, 0), ("P", -8, 9)):
        rows = {k: np.array(v) / DATA["unit"] for k, v in DATA[arm].items()}
        for k, row in rows.items():
            u, v, a, b, x, y, t, m, p, step, tag, net, total = row
            if k.startswith("parked"):
                assert max(abs(step), abs(tag), abs(net), abs(total), p) < 1e-8
                continue
            assert abs(net - (v - initial) / 108) < 1e-8
            assert net >= p / 108 if arm == "N" else net <= -8 * p / 108
            assert abs(step - (v - u) / 108) < 1e-8
            assert abs(step - pi * (a - b) / 2) < 1e-8
            assert abs(tag - delta * (y - x) / 108) < 1e-8
            assert abs(tag - pi * (t - m) / 2) < 1e-8
            # Sufficient resolution including rounding, for either sign.
            assert abs(a - b) > 2.01e-4 and abs(t - m) > 8.01e-6
            assert abs(y - x) > 0.00101 and abs(v - u) > 0.0101
            assert step * (a - b) > 0 and tag * (t - m) > 0
        f, r = rows["free_7"], rows["flip_7"]
        assert f[0] == r[0] and f[4] == r[4]
        assert f[10] * r[10] < 0
        if arm == "P":
            assert f[9] < -0.031 and r[9] > 0.010
        assert abs(f[12] - f[11]) > 0.003
        assert abs((f[12] - f[11]) - (r[12] - r[11])) < 1e-8
        assert abs((f[5] + r[5]) / 2 - SOURCE[arm]["copied_7"][3] / DATA["unit"]) < 2e-9


def test_held_odd_contrast():
    # Independent clock errors for 1e-7 on each of the three pilot rates.
    # An electric difference of two means lies in [-9,9] on this contact.
    g, chi, _ = w.calibrate()
    factor = chi / (2 * g)
    worst = (chi + 3.6e-6) / (2 * (g - 2.1e-6))
    least = (chi - 3.6e-6) / (2 * (g + 2.1e-6))
    forecast_error = 9 * max(worst - factor, factor - least) + 0.010 * worst
    assert forecast_error < 0.000081
    assert forecast_error + 0.0002 < 0.000281
    for arm in "NP":
        for label in ("free_3", "free_7", "flip_7"):
            u, v, a, b = np.array(DATA[arm][label][:4]) / DATA["unit"]
            assert abs(factor * (v - u) - (a - b)) < 2e-9
            assert abs(a - b) > 0.00078


def test_first_receipt_distinguishability():
    # The phase-flipped and original records average to an unread bit.
    for arm, cap, needed, limit in (
        ("N", 0.50072, 0.479, 0.94),
        ("P", 0.50111, 0.737, 0.84),
    ):
        i, o = (SOURCE[arm]["7"][j] / DATA["unit"] for j in (1, 3))
        assert 2 * ((o - 0.00100001) / (o + i) - cap) > needed
        assert (1 + sqrt(1 - needed**2)) / 2 < limit
    # A name reader at 7 after B commutes with all subsequent contacts through C.
    layers = w.o.schedule()
    assert all(j not in (6, 7) for j in layers[2])
    assert 8 in layers[2] and 8 not in layers[1]
