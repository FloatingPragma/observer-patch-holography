"""Independent comparisons for the onset controls."""

import json
from math import cos, hypot, pi, sin, sqrt

import numpy as np

from . import switch as m


def test_pair():
    receipt = m.run()
    m.check(receipt, json.loads((m.pair.HERE / "switch.json").read_bytes()))
    assert len(receipt["cases"]) == 13
    assert {v["write"] for v in receipt["cases"]} == {0, 3}
    g = pi / 4
    w = hypot(g, 1 / 24)
    p = (g * sin(w) / w) ** 2
    for case in receipt["cases"]:
        s = 1 if case["write"] == 0 else -1
        # Drop the common phase and form the two terminal ports directly.
        a = cos(w) + 1j * s * sin(w) / (24 * w)
        b = 1j * g * sin(w) / w
        v = case["active"]
        assert abs(v["transfer"] - p) < 1e-13
        assert abs(v["odd"] - abs(a - b) ** 2 / 2) < 1e-13
        assert abs(v["turned_odd"] - abs(1j * a - b) ** 2 / 2) < 1e-13
        assert abs(v["contrast"] ** 2 - p * (1 - p)) < 2e-15
        assert case["overlap_bound_at_0_0001"] < 0.060
        c = case["cases"]
        assert abs(c["copied_quiet"]["quiet_odd"] - 0.5) < 1e-13
        assert c["copied_active"]["contrast"] == 0
        assert c["both"]["program_overlap"] == 0
        for key in ("copied_active", "copied_quiet"):
            assert abs(c[key]["program_overlap"] - sqrt(1 - p)) < 1e-13
    assert abs(receipt["closed"][2] - receipt["delays"][1][2]) > 0.49
    assert receipt["closed_error_floor"] > 1.52e-5
    assert receipt["two_wait_error_floor"] > 0.00724


def test_tight_overlap():
    for p in (0.01, 0.3, 0.5, 0.74, 0.999):
        for fraction in (0, 0.2, 0.8, 1):
            j = fraction * sqrt(p * (1 - p))
            z = m.ceiling(p, j)
            a = np.array([z, 1j * j / sqrt(p)])
            b = np.array([0, sqrt(p)])
            assert abs(np.linalg.norm(np.r_[a, b]) - 1) < 2e-15
            assert abs(abs(np.vdot(a, b)) - j) < 2e-15
            assert abs(z**2 - (1 - fraction**2) * (1 - p)) < 1e-14


def test_stationary_channels():
    # Random channels of system and two retained levels. Compare with
    # the auxiliary first-click tree only in this independent check.
    rng = np.random.default_rng(2026120113)
    for _ in range(100):
        a = rng.normal(size=(8, 4)) + 1j * rng.normal(size=(8, 4))
        ks = np.linalg.qr(a)[0].reshape(2, 4, 4)
        rho = np.diag([1.0, 0, 0, 0])
        live = rho.copy()
        p, q = [], []
        for _ in range(3):
            rho = sum(k @ rho @ k.conj().T for k in ks)
            live = sum(k @ live @ k.conj().T for k in ks)
            p.append(sqrt(np.trace(rho[2:, 2:]).real))
            q.append(sqrt(np.trace(live[2:, 2:]).real))
            live[2:, :] = 0
            live[:, 2:] = 0
        assert q[2] <= q[0] + 2 * q[1] + 1e-13
        assert p[2] <= sum(q) + 1e-13
        assert p[2] <= 5 * p[0] + 3 * p[1] + 1e-13
    w = hypot(pi / 4, 1 / 24)
    gate = cos(w) * np.eye(2) + 1j * sin(w) / w * np.array(
        [[1 / 24, pi / 4], [pi / 4, -1 / 24]]
    )
    for waits in range(8):
        v = m.delay(gate, waits, waits + 3)
        assert v[:waits] == [0] * waits
        assert abs(v[waits] - abs(gate[1, 0]) ** 2) < 1e-13


def test_closed_recurrence():
    rng = np.random.default_rng(2026120113)
    w = hypot(pi / 4, 1 / 24)
    for _ in range(20):
        v = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
        phases = np.linalg.eigvals(v)
        roots = [
            x / y for i, x in enumerate(phases) for j, y in enumerate(phases) if i != j
        ]
        poly = np.poly([1, np.exp(2j * w), np.exp(-2j * w), *roots])[::-1]
        diff = [
            np.linalg.norm(np.linalg.matrix_power(v, n)[2:, 0]) ** 2
            - (pi / 4 * sin((n - 1) * w) / w) ** 2
            for n in range(16)
        ]
        assert abs(poly[0]) - 1 < 1e-12 and abs(poly[0]) > 1 - 1e-12
        assert abs(poly @ diff) < 1e-10
        assert sum(abs(poly)) < 2**15
