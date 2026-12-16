"""Direct generators and endpoint interchanges versus the terminal sign reader."""

import json
from math import asin, hypot, pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import visit_phase as vp


def same(got, want):
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-11)


def test_signed_readings_and_reciprocity():
    s, a, labels, edges = vp.apparatus()
    chart = vp.charts
    for t in (-pi / 6, pi / 6):
        pulses = expm(1j * t * chart.booked_generators()[3]) @ expm(
            1j * t * chart.booked_generators()[0]
        )
        same(
            pulses[:, [0, 3]], np.eye(5)[:, [0, 3]] * np.exp(1j * t * np.array([1, -1]))
        )
    data = vp.readout()
    lookup = {tuple(row): k for k, row in enumerate(labels)}
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    rho = vp.inputs()
    for t in range(1, 10):
        before = a
        a = gates[(t - 1) % 3] @ a
        for e in vp.ACTIVE.get(t, []) + vp.IDLE.get(t, []):
            i, j = map(vp.SEATS.index, e)
            left = np.flatnonzero(labels[:, i] == 1)
            exchanged = labels[left].copy()
            exchanged[:, [i, j]] = exchanged[:, [j, i]]
            right = [lookup[tuple(row)] for row in exchanged]
            for state, rows in zip((before, a), data[t, e], strict=True):
                u, v = state[left], state[right]
                x, y, z = vp.quadratures(rows)
                same(x + 1j * y, np.einsum("ij,bji->b", 2 * u.conj().T @ v, rho))
                same(z, np.einsum("ij,bji->b", u.conj().T @ u - v.conj().T @ v, rho))
                if e in vp.ACTIVE.get(t, []):
                    reverse = vp.trials(labels, edges, e[::-1], state, rho)
                    same(vp.quadratures(reverse), [x, -y, -z])


def test_whole_cycle():
    r = vp.report()
    saved = json.loads(vp.OUT.read_text())
    for k in ("manifest", "arms", "settings", "clock_columns"):
        assert r[k] == saved[k]
    for k in (
        "records",
        "actions",
        "wait_phases",
        "incident_phase_change",
        "control_first_arm",
    ):
        assert r[k].keys() == saved[k].keys()
        for name, value in r[k].items():
            same(value, saved[k][name])
    for k in ("minimum_active", "minimum_idle", "clock"):
        same(r[k], saved[k])
    rows = {(int(k[0]), k[1:]): np.asarray(v) for k, v in saved["records"].items()}
    gates, wait, clock = vp.infer(rows)
    for action in gates.values():
        same(action[:, 0], pi / 4)
        same(action[:, 1], 1 / 216)
    for e, n in zip(("21", "56", "X4", "41", "X1"), (1, 1, 2, 1, 3), strict=True):
        same(wait[e], n / 108)
    same(clock, r["clock"])
    same(clock[:, 0:2], 1)
    same(clock[:, 2:], 2 / 108)
    net = [rows[t, "21"][0, :, 0] - rows[t, "21"][1, :, 0] for t in (6, 9)]
    assert min(net[0]) > 0.65 and max(net[1]) < -0.08
    assert r["incident_phase_change"]["8X4"][-1] > 0.2
    # At write 7 only 45 can send the visitor to 5. Its flux is the signed
    # difference of the 45 imbalances divided by two.
    p5 = (rows[7, "45"][0, :, 0] - rows[7, "45"][1, :, 0]) / 2
    arms = json.loads(vp.cp.OUT.read_text())["arms"]
    same(
        p5[::2] - p5[1::2],
        [arms[x]["seven"][4] - arms[x]["six"][4] for x in ("F", "R", "V0", "U")],
    )
    for settings, expected in (
        (dict(stretch=1.125), [1.125, 1, 2 / 108, 2 / 108]),
        (dict(extra=0.002), [1, 1, 2 / 108, 2 / 108 + 0.002]),
    ):
        _, _, observed = vp.infer(vp.readout(**settings))
        same(observed, np.tile(expected, (8, 1)))


def test_bounds():
    data = json.loads(vp.OUT.read_text())
    assert data["minimum_active"] > 0.08 and data["minimum_idle"] > 0.045
    e = 1e-8
    c = (2 + 2 / sqrt(3)) * e
    w = hypot(pi / 4, 1 / 216)
    assert np.tan(w) < 1.01
    d = (hypot(2 * e, 2 * c) + 1.01 * 2 * c) / (0.08 - 2 * c)
    lag = 2 * asin(sqrt(2) * c / 0.045)
    ratio = (lag + 2 * d) / (1 / 108 - 2 * d)
    assert d < 1.65e-6 and lag < 2e-6 and ratio < 0.00058
    hi = 2 * (1 / 216 + d) * (1 + 1 / (1 - ratio)) / (1 - ratio)
    lo = 2 * (1 / 216 - d) * (1 + 1 / (1 + ratio)) / (1 + ratio)
    assert max(hi - 2 / 108, 2 / 108 - lo) + lag < 0.000026
