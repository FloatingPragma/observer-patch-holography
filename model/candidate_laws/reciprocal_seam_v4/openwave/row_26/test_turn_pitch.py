"""Independent two-link calibration and controls on the paired turning proposal."""

import json
from math import acos, asin, cos, pi, sin, sqrt

import numpy as np
import pytest

from ...runner import check
from . import turn_pitch as t

DATA = json.loads(t.OUT.read_bytes())


def test_native_and_opposite_flow():
    check(t.read(), DATA)
    assert DATA["angular_reading"] is None
    links = t.waves.wiring(False)
    for f in (-1, 0):
        s, ix, _ = t.waves.short.alternating(links, f, t.waves.PATH)
        for d in DATA["runs"]:
            if d["f"] != f:
                continue
            # Reverse the pitch without changing the branch. The other ray
            # at this same pitch is needed to restore the sign of the current.
            a, b = t.launch(s, ix, -d["k"], 1)
            assert abs(5 * (b[1] - a[1]) + d["v"]) < 1e-12
            with pytest.raises(ValueError):
                t.bounds(dict(d["pair"][1], hits=[a, b]))


def test_local_block_projection():
    for d in DATA["runs"]:
        k, v, theta = d["k"], d["v"], d["omega"]
        g = pi / 4
        w = (6 * d["f"] + 9) / 216
        a = sqrt(g * g + w * w)
        b = cos(a) + 1j * w * sin(a) / a
        h = 1j * g * sin(a) / a
        first = np.array([[b, h], [h, b.conjugate()]])
        assert 0 < k < 0.1 and 0 < theta < 0.11
        edge = acos(1 - abs(h) ** 2 * (2 * (w / g) ** 2 + 1 - cos(0.1)))
        assert edge * sin(edge) / (abs(h) ** 2 * 0.1 * sin(0.1)) < 2.14
        assert abs(v - abs(h) ** 2 * sin(k) / sin(theta)) < 1e-12
        assert abs(theta / (k * v) - d["target"]) < 5e-11
        for row in d["pair"]:
            sign = row["branch"]
            z = -np.exp(1j * sign * k)
            transfer = np.array([[b, h / z], [h * z, b.conjugate()]]) @ first
            # Spectral projector at the selected sign, without solving for a spinor.
            u = (transfer - np.eye(2) * np.exp(1j * sign * theta)) / (
                -2j * sign * sin(theta)
            )
            before = first @ u @ first.conj().T
            for hits, rho in zip(row["hits"], (before, u), strict=True):
                np.testing.assert_allclose(
                    hits, np.tile(rho.diagonal()[::-1], 2) / 5, atol=2e-12, rtol=0
                )
            for n, raw in enumerate(row["returns"], 1):
                p = np.linalg.matrix_power(transfer, n)
                expected = [
                    abs(np.vdot(r, p @ r)) ** 2 / 5 for r in t.waves.short.PROBES
                ]
                np.testing.assert_allclose(raw, expected, atol=1e-13, rtol=0)
            a, beta = row["alpha"]
            tol = 3e-5 if d["target"] == 15 else 3.7e-6
            assert d["target"] - tol < a < d["target"] < beta < d["target"] + tol
            assert abs(asin(5 * row["fringes"][1] - 1) - sign * k) < 1e-13
            with pytest.raises(ValueError):
                t.bounds(row, 5e-3)


def test_offset_cancels_only_in_pair():
    for d in DATA["runs"]:
        r, k, v, omega = d["r"], d["k"], d["v"], d["omega"]
        q = sqrt(1 - r * r)

        # Tangent initial Hamilton equations with a common radial potential.
        def slope(s, g, physical=k):
            force = -g + s * (r * omega / q + q * physical * v / r)
            return -s * q * force / physical / (q * v / r)

        for g in (0.01, -0.03):
            assert abs(slope(1, g) + 2 * q) > 0.03
            assert abs((slope(1, g) + slope(-1, g)) / 2 + 2 * q) < 2e-12
            shifted = (slope(1, g, pi + k) + slope(-1, g, pi + k)) / 2
            assert abs(shifted + q + d["carrier"] * r**2 / q) < 1e-12
            assert shifted + 2 * q > 0.84
