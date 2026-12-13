"""Independent two-site exponentials and phase identifiability controls."""

import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import port


def test_booked_reports():
    saved = json.loads(Path(port.__file__).with_suffix(".json").read_text())
    check(port.read(), saved)
    bank = saved["booked"]
    assert bank["portable_max_change"] < 1e-13
    assert bank["active_only_max_change"] > 0.022
    # Idle corrected weak diagonal blade in the balanced five-label order.
    d = []
    for q, held in zip((1, 1, 1, 0, -3), (23, 23, 23, 14, 14), strict=True):
        h = pi / 4 * np.array([[1, -1], [-1, 1]]) + np.diag([held, held + q * q]) / 108
        d.append(expm(-2j * h)[1, 0])
    for (a, r), p in zip(
        ((0, 0), (port.PROBE, port.PROBE), (port.PROBE, 0)),
        bank["corrected_idle_blade_3"],
        strict=True,
    ):
        x = d * np.exp(-2j * np.array([r, r, r, a, r]))
        got = (abs(x) ** 2).mean() / 2 + (sum(x).conjugate() * (x[3] - x[4])).imag / 25
        assert abs(got - p) < 1e-13


def test_full_ramsey():
    # Basis 16-upper, 16-lower, 12-upper, 12-lower. The store charge
    # is 0,+3,0,+3. The link readings are 0,0,0,+3 respectively.
    h0 = np.kron(pi / 4 * np.array([[1, -1], [-1, 1]]), np.eye(2))
    h0[3, 3] += 9 / 108

    def pulse(j, sign):
        p = np.eye(4, dtype=complex)
        p[:2, :2] = expm(
            sign * 1j * pi / 6 * port.charts.booked_generators()[j, 3:, 3:]
        )
        return p

    for n in (0, 1, 2, 4, 7):
        for a, r in ((0, 0), (0.32, -0.08), (0.27, -0.13)):
            h = h0 + np.diag([a, r, a, r])
            v = expm(-1j * n * h) @ pulse(0, 1)[:, 0]
            out = port.ramsey(n, a, r)
            for j in (0, 1):
                prob = abs(pulse(j, -1) @ v) ** 2
                np.testing.assert_allclose(prob, out["reports"][j], rtol=0, atol=1e-13)
            if n == 2:
                assert out["recovered"] is None
                continue
            z = complex(*out["recovered"])
            assert abs(z - np.exp(-1j * n * (a - r))) < 1e-12
            assert abs(complex(*port.ramsey(n, a, r, True)["recovered"])) < 1e-12
        np.testing.assert_allclose(
            port.ramsey(n, 0.32, -0.08)["reports"],
            port.ramsey(n, 0.27, -0.13)["reports"],
            rtol=0,
            atol=1e-13,
        )
