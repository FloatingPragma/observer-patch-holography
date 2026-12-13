"""Reconstruct the price from the two signs and exercise both controls."""

from pathlib import Path
import json
from math import pi

import numpy as np

from ...runner import check
from . import stationary as s

DATA = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())


def test_receipt_and_detector():
    check(s.read(), DATA)
    for row in DATA["settings"] + [DATA["quarter"]]:
        q = row["randomized"] / s.SCALE
        a, b = row["ports"]
        assert abs(a["probability"] + b["probability"] - 1) < 1e-13
        x = 0
        for sign, port in zip((1, -1), (a, b), strict=True):
            yes, no = port["joint_yes"], port["joint_no"]
            assert min(yes, no) > 0
            p = yes + no
            assert abs(p - port["probability"]) < 1e-13
            reconstructed = port["field"] + 11 * pi / 2 * port["mean_odd"]
            assert abs(s.SCALE * yes / p - reconstructed) < 1e-12
            assert abs(reconstructed - port["duration"]) < 1e-12
            x += sign * ((1 - q) * yes - q * no)
        assert abs(x - row["contrast"]) < 1e-13
        assert x > 4 * 0.001
        assert row["difference"] > 0.23
    assert DATA["quarter"]["ports"][1]["duration"] < 9.90278
    assert DATA["quarter"]["difference"] > 0.27714


def test_calendar_and_which_arm_control():
    args = s.r.layouts()
    chart, q, power, delta = args
    for layers in [
        chart["layers"],
        [[10, 6, 2], [9, 5, 1], [8, 4, 0], [7, 3]],
        [[5], [2, 10, 6], [1, 7, 3, 9], [0, 4, 8]],
    ]:
        test = dict(chart, layers=layers)
        for i, (k, _, values) in enumerate(s.r.calculate(test, q, power, delta, 1.0)):
            rec, rev = [s.ports(k, values, power, z) for z in (s.Z, -s.Z)]
            check(rec, DATA["settings"][i])
            for a, b in zip(rec["ports"], rev["ports"], strict=True):
                assert abs(a["probability"] + b["probability"] - 1) < 1e-13
                # Unread random reversal erases the arm coherence at fixed sign.
                avg = s.SCALE * (a["joint_yes"] + b["joint_yes"])
                assert abs(avg - s.r.price(k)) < 1e-12


def test_phase_readout_on_direct_small_matrices():
    # Check the moment-to-port identity independently of rank and order.
    from scipy.linalg import expm

    rng = np.random.default_rng(480)
    h = np.zeros((5, 5), complex)
    u = np.eye(5, dtype=complex)
    for _ in range(4):
        v = rng.standard_normal((5, 5)) + 1j * rng.standard_normal((5, 5))
        g = v.conj().T @ v / 13
        h += u.conj().T @ g @ u
        u = expm(-1j * g) @ u
    for z in [s.Z, -1j]:
        for sign in (1, -1):
            a = (np.eye(5) + sign * z * u) / 2
            rho = a @ a.conj().T / 5
            np.testing.assert_allclose(u @ rho @ u.conj().T, rho, atol=1e-13, rtol=0)
            expected = (np.trace(h) + sign * (z * np.trace(h @ u)).real) / 10
            assert abs(np.trace(h @ rho) - expected) < 1e-13
