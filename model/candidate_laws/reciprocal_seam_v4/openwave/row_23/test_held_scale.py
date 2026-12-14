"""Local comparison on every exchange orbit, fresh replay and held contrasts."""

import json

import numpy as np
from scipy.linalg import expm

from . import held_scale as h

DATA = json.loads(h.OUT.read_bytes())
OLD = json.loads(h.t.OUT.read_bytes())


def test_arbitrary_inputs_and_price_changes():
    # Independent two-site calculation, including arbitrary spectator entanglement.
    swap = np.array([[0, 1], [1, 0]])
    right = np.diag([0, 1])
    for e in range(-6, 7):
        for q in (-3, 1):
            d = q * (2 * e + q)
            assert d % 2
            for g, chi in [(np.pi / 4, 1 / 108), (0.56, -0.014), (0.34, 0)]:
                energy = chi * np.diag([e**2, (e + q) ** 2])
                u = expm(-1j * (energy - g * swap))
                delta = u.conj().T @ right @ u - right
                parity = u.conj().T @ swap @ u - swap
                assert abs(delta).max() > 0.05
                np.testing.assert_allclose(
                    parity / d, (chi / g) * delta, atol=1e-14, rtol=0
                )


def test_replay_and_old_endpoints():
    replay = h.read()
    for label in h.KEYS:
        rows = replay.pop(label)
        for j, row in rows.items():
            for key, panel in row.items():
                assert abs(np.array(panel) - DATA[label][j][key]).max() <= 50
        for j, key in [("7", "near"), ("0", "far_11")]:
            terminal = np.array(rows[j]["after"])[:, 3] / h.UNIT
            old = np.array(OLD[label][key][:2]).ravel() / OLD["unit"]
            np.testing.assert_allclose(terminal, old, atol=1e-9, rtol=0)
    assert replay == {k: DATA[k] for k in replay}


def test_first_arrival_and_resolution():
    flow, r = h.calibration(OLD, DATA)
    assert abs(flow) > 0.00796
    assert abs(r - 1 / (27 * np.pi)) < 1e-10
    eps = 8e-8
    error = (1 + 3 * r) * eps / (abs(flow) - 3 * eps)
    assert error < 1.05e-5
    for label in h.KEYS:
        for j, row in DATA[label].items():
            before = np.array(row["before"]) / h.UNIT
            assert abs(before[:2, 3] - before[2:, 3]).max() < 1e-10
            if j == "7":
                assert abs(before[:2, 1] + before[2:, 1]).max() < 1e-10
            forecast, direct = h.signals(row, r)
            assert abs(forecast - direct).max() < 1e-9
            assert abs(direct).min() > 0.000264
            if j == "0":
                bad, new = h.signals(row, r, "changed")
                assert abs(bad - 1.25 * new).max() < 1e-9
                assert (
                    abs(bad - new)
                    > 2 * ((4 * eps + 1.25 * error * abs(new)) / (r - error) + 2 * eps)
                ).all()
    row = DATA["lower"]["0"]
    change = (np.array(row["after"]) - row["before"]) / h.UNIT
    # Forcing the plain sign into the same calibration as d=-3 at the launch
    # reverses both lower signals at the far end.
    plain = (change[:2, 2] - change[2:, 2]) / (3 * r)
    assert (plain * h.signals(row, r)[1] < 0).all()
