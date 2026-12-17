"""Check the balanced visit against separate link and line measurements."""

import json
from hashlib import sha256
from math import hypot, pi, sin

import numpy as np

from . import balanced_visit as b

DATA = json.loads((b.HERE / "balanced_visit.json").read_bytes())


def read(key):
    return np.asarray(DATA[key]) / DATA["unit"]


def hop(change):
    w = hypot(pi / 4, change / 216)
    return (pi / 4 * sin(w) / w) ** 2


def test_replay():
    fresh = b.report()
    assert set(fresh) == set(DATA)
    assert fresh["guide_sha256"] == sha256(b.u.profile.ARCHIVE.read_bytes()).hexdigest()
    for k, value in fresh.items():
        if k in (
            "delayed",
            "conditional_open_start_by_destination_N_P",
            "five_lower_at_7",
            "six_E7_eq_6",
        ):
            np.testing.assert_allclose(value, DATA[k], atol=3, rtol=0)
        else:
            assert value == DATA[k]


def test_opposite_switches_and_held_cut():
    h = hop(9)
    (e0, a0), (e1, a1) = map(read, ("square_odd_at_2", "square_odd_at_3_open"))
    np.testing.assert_allclose(e1 - e0, [9 * h, -9 * h], atol=1e-8, rtol=0)
    np.testing.assert_allclose((a0 - a1) * pi / 2, (e1 - e0) / 108, atol=1e-8, rtol=0)
    assert abs(a1.sum() - a0.sum()) < 1e-8
    r, s = read("five_lower_at_7")[0, :2]
    expected = np.array([0, s, h * r, (1 - h) * s]) * hop(27)
    for rates in read("six_E7_eq_6"):
        np.testing.assert_allclose(rates, expected, atol=1e-8, rtol=0)
        assert rates[2:].sum() - rates[:2].sum() > 0.00649


def test_cancellation_and_failure_control():
    bridge = json.loads((b.HERE / "bridge.json").read_bytes())
    assert bridge["homes"] == DATA["homes"] and bridge["manifest"] == DATA["manifest"]
    assert bridge["pair"] == DATA["guard_N_P"]
    h = hop(9)
    costs = read("conditional_open_start_by_destination_N_P")
    np.testing.assert_allclose(
        costs[0, [0, 1], [1, 0]],
        np.array(bridge["delayed_after_change"]) / bridge["unit"],
        atol=1e-7,
        rtol=0,
    )
    balance = np.array([[-1, 1], [1, -1]])
    contrasts = (costs * balance).sum(axis=(1, 2))
    assert contrasts[0] > 0.2273 and contrasts[1] < -0.075
    full = read("delayed")
    diff = full @ [-1, -1, 1, 1]
    np.testing.assert_allclose(diff, h * contrasts, atol=3e-8, rtol=0)
    # Every additive starting and destination fee cancels. An extra price
    # proportional to charge can still reverse the isolated nine's order.
    shifted = costs + np.array([0.4, -0.6]) + np.array([[0.7], [-0.8]])
    np.testing.assert_allclose((shifted * balance).sum((1, 2)), contrasts, atol=1e-12)
    assert b.u.cost_error() * 25 < 0.0031
    assert (8 * pi / 2 + 36 / 3) * 4e-5 < 0.001
    assert diff[0] - 4 * 0.005 > 0.093 and diff[1] + 4 * 0.005 < -0.017


def test_common_turn_cannot_reverse_the_sign():
    costs = read("conditional_open_start_by_destination_N_P")
    for angle in (0.0, 0.2, 1.0, pi / 2):
        c, s = np.cos(angle), np.sin(angle)
        turn = np.exp(0.37j) * np.array([[c, s * 1j], [s, -c * 1j]])
        movement = abs(turn.T) ** 2 - np.eye(2)
        signs = (costs * movement).sum(axis=(1, 2))
        assert signs[0] >= -1e-12 and signs[1] <= 1e-12
    # Donor-dependent routing can make both contrasts negative.
    movement = np.array([[0, 0], [1, -1]])
    assert np.all((costs * movement).sum(axis=(1, 2)) < 0)
