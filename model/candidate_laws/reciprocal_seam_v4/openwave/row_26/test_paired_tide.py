"""Finite pulse controls and an independent analytic clock and curvature comparison."""

import json
from math import atanh, exp, log

import numpy as np
import pytest

from . import paired_tide as p


def test_two_colours_and_time_reflection():
    # Direct propagation of distinguishable 2,3 marks vs symmetric plus wedge.
    offsets = np.array([-3, -1, 0, 1, 3])
    for path in (0, 1):
        matrices = p.kernels(path, 5, offsets)
        direct = p.tail.arm(path, 5, offsets)
        np.testing.assert_allclose(matrices["third"], direct, rtol=0, atol=1e-14)
        for kernel in matrices.values():
            np.testing.assert_allclose(kernel, kernel[::-1, ::-1].T, rtol=0, atol=1e-14)
    for n in (160, 960):
        early, centre, late = [p.source(n, d) for d in p.CENTRES]
        assert early["empty"] == late["empty"]
        assert late["energy"] / early["energy"] == pytest.approx(17 / 15, abs=2e-12)
        assert centre["energy"] == pytest.approx(
            (early["energy"] + late["energy"]) / 2, abs=2e-12
        )


def test_held_responses():
    saved = json.loads(p.OUT.read_text())
    run = p.report()
    for new, old in zip(run["pairs"], saved["pairs"], strict=True):
        assert new["stops"] == old["stops"]
        for name in ("third", "shared"):
            for key in ("z_slope", "unit_imag_change"):
                np.testing.assert_allclose(
                    new[name][key], old[name][key], rtol=1e-8, atol=1e-16
                )
    for name in ("third", "shared"):
        z = np.array([row[name]["unit_imag_change"] for row in run["pairs"]])
        assert np.max(z) < -1e-7
        assert z[0, 0] == pytest.approx(z[0, 2], abs=2e-16)
        a, b, c, d = -z[:, ::2].ravel()
        eps = 5e-10
        assert (a + eps) * (d + eps) < (b - eps) * (c - eps)
        scale = np.outer([0.125, -4], [3, 1, 0.25])
        assert p.cross_ratio(z * scale) == pytest.approx(p.cross_ratio(z))
        ideal = np.outer([120, 120 * 68 / 343], [15, 16, 17])
        assert p.cross_ratio(ideal * scale) == pytest.approx(1)
        assert run["checks"][name]["cross_ratio"] == pytest.approx(
            saved["checks"][name]["cross_ratio"], abs=1e-8
        )


def test_common_clock_and_two_gains():
    u, v = 1 / 4, 1 / 2
    radii = []
    for a, b in p.APPOINTMENTS:
        assert a * b == 15 / 64
        assert a < 0.45625 < 0.54375 < b
        assert abs(log(4 * a * b) / 2) < 0.05
        radii.append((b - a) / (b + a))
    # The held physical tag schedule uses calibrated clocks, not rounded guide times.
    for launch in (-0.168, -0.166):
        for r in (u, v):
            t = launch + atanh(r) - atanh(u)
            assert 0.01 < exp(t - atanh(r)) / 2 < 0.45625
            assert 0.54375 < exp(t + atanh(r)) / 2 < 0.99
    for clock, length in ((1, 1), (1, -1), (0.4, -0.8)):
        # Direct static metric, varied at fixed areal radius.
        t = 1e-18j

        def lapse(r):
            return -t * clock / (r * (1 - r**2))

        def tide(r):
            h = 1 - r**2
            f = h - 2 * t * (length / r + (clock - length) * r)
            df = -2 * r + 2 * t * (length / r**2 - (clock - length))
            n = -r / h + t * clock * (1 / r**2 - 3) / h**2
            dn = -(1 + r**2) / h**2 + t * clock * (
                -2 / (r**3 * h**2) + 4 * r * (1 / r**2 - 3) / h**3
            )
            base = -f * (dn + n**2) - n * df / 2
            three_weyl = (1 - f) / r**2 + (df / 2 + f * n) / r + base
            return h * three_weyl.imag / (3 * t.imag)

        spacing = (lapse(v) - lapse(u)).imag / t.imag
        first, held = map(tide, radii)
        assert held == pytest.approx(first * 68 / 343, abs=1e-12)
        np.testing.assert_allclose(
            p.invert(first, spacing), [clock, length], atol=1e-12
        )
