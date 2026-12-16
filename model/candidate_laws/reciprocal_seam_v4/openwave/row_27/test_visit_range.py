"""Check conditional statements on the full neutral space and on unequal links."""

import json

import numpy as np
from scipy.linalg import expm

from . import visit_range as vr


def test_replay_and_deadline():
    saved = json.loads(vr.OUT.read_text())
    data = vr.report()
    for key in ("manifest", "names", "start", "depth"):
        assert data[key] == saved[key]
    for key in (
        "mean_periods",
        "normalized_35_45_14_25",
        "tours_over_recurrence",
        "origin_rates_4_5",
    ):
        np.testing.assert_allclose(data[key], saved[key], atol=2e-12, rtol=0)
    for key in ("from_4", "from_5"):
        for k, v in data[key].items():
            np.testing.assert_allclose(v, saved[key][k], atol=2e-12, rtol=0)
    fit, held = data["from_4"], data["from_5"]
    assert held["four_periods"][0] < fit["predicted_53"] < held["four_periods"][1]
    a, b = held["ratio_at_error_005"]
    assert np.sqrt(3) < 1.830 < a < 2 < b < 2.138
    x, y, u, v = data["normalized_35_45_14_25"]
    np.testing.assert_allclose((x / y, u / v), (2, 1), atol=2e-12, rtol=0)


def test_depth_versus_appointment_counts():
    clocks = vr.report()
    target = json.loads(vr.pm.OUT.with_name("interval_phases.json").read_text())
    assert clocks["names"] == target["names"]
    assert clocks["manifest"] == target["manifest"]
    for centre, values in target["matched"].items():
        i = 6 if centre == "X" else int(centre) - 1
        layer = np.bincount(clocks["depth"][i], minlength=6)
        assert layer[0] == 1
        assert layer[1:].tolist() == values["outer_shells"]


def test_monitored_branches():
    """Direct amplitudes at each write. No hitting-time or Markov formula."""
    pv = vr.pm.pv
    s, _, launch, labels = pv.guide.open_guide(
        pv.guide.registration()["1235"], [3], [1]
    )
    u = np.eye(len(labels), dtype=complex)
    for layer in s.layers:
        u = expm(-1j * s._generator(layer)) @ u
    seat = [np.flatnonzero(a == 1) for a in labels.T]
    first = np.linalg.matrix_power(u, 19) @ launch
    data = vr.report()

    def step(i, j, state):
        return u[np.ix_(seat[j], seat[i])] @ state

    def effect(x):
        return x.conj().T @ x

    a = first[seat[3]]
    num = sum(effect(step(3, j, a)) for j in (4, 5))
    np.testing.assert_allclose(
        num, data["from_4"]["p45"] * effect(a), rtol=0, atol=1e-13
    )
    a = first[seat[4]]
    live = [(4, a)]
    win = np.zeros((20, 20), dtype=complex)
    for _ in range(3):
        remaining = []
        for i, state in live:
            for j in range(7):
                b = step(i, j, state)
                if j == 2:
                    win += effect(b)
                elif j != 4 and np.max(abs(b)) > 1e-14:
                    remaining.append((j, b))
        live = remaining
    assert {i for i, _ in live} == {3, 5}
    upper = win + sum(effect(b) for i, b in live if i == 3)
    for score, ref in zip((win, upper), data["from_5"]["three_periods"], strict=True):
        np.testing.assert_allclose(score, ref * effect(a), atol=1e-13, rtol=0)


def test_unequal_and_reversed():
    # Hand-built control, not a second registered guide. Branch order X,2,4.
    n = 7
    p = np.eye(n)
    d = 0
    for i, j, a in [
        (6, 2, 0.3),
        (3, 4, 0.6),
        (1, 2, 0.7),
        (4, 5, 0.4),
        (2, 3, 0.52),
        (0, 1, 0.8),
    ]:
        edge = np.eye(n)[i] - np.eye(n)[j]
        p = p @ (np.eye(n) - a * np.outer(edge, edge))
        if {i, j} in ({2, 3}, {3, 4}):
            d += (1 - a) / a
    for table, sign in ((p, -1), (p.T, 1)):
        m, ranges = vr.clocks(table)
        assert abs(ranges[2, 4] - d) < 1e-12
        assert abs(vr.cycle(m, 6, 1, 3) - vr.cycle(m, 6, 3, 1) - sign) < 1e-12
