"""Independent interval checks and same-angle controls for the proposed mirror."""

import json

from flint import arb, ctx
import numpy as np
import pytest

from . import turn_delays as d


def test_current_and_clock_controls():
    archive = json.loads(d.OUT.read_bytes())
    runs = json.loads(d.PITCH.read_bytes())["runs"]
    for row, (_, p, c, k, omega, v, b) in zip(
        archive["fields"], d.settings(), strict=True
    ):
        for i, run in enumerate(r for r in runs if r["f"] == row["f"]):
            for trial in run["pair"]:
                start, end = trial["hits"]
                assert abs(5 * (end[1] - start[1]) - v[i]) < 1e-10
                assert trial["alpha"][0] < row["alpha"][i] < trial["alpha"][1]
        for key, expected in (("k", k), ("v", v), ("b", b)):
            np.testing.assert_allclose(row[key], expected, atol=1e-10, rtol=0)
        panel = row["synthetic"]
        rec = d.panel(row["f"], p, c, k, omega, v, b)["synthetic"]
        for key, x in panel.items():
            assert rec[key] == pytest.approx(x, rel=1e-7, abs=1e-9)
        assert panel["carrier"]["radial_gain"] > 0
        assert panel["uncorrected_wait_gamma"] < -6
        assert 0.258 < panel["reversed_lapse"]["gamma"] < 0.26
        for h in (1e-3, 1e-4):
            times = d.mirror(p, c, omega, h, -1)
            for wait in (0, 0.0002):
                estimate = d.read(times + wait, v, b)
                assert abs(estimate["gamma"] + 1 / np.sqrt(15)) < h


def ray(k, p, c, log_ratio, offset=0):
    """Local ray at X, then its travel integrand 1/(z v) at z=N/N_X."""
    w = (c - p * (1 - k.cos())).acos()
    v = p * k.sin() / w.sin()
    x = (-log_ratio).exp()
    e = (w + offset) * x
    u = 1 + (e.cos() - c) / p
    assert -1 < u < 1
    return w, v, x * e.sin() / (p * (1 - u * u).sqrt())


def test_finite_station_with_unknown_common_wait():
    # No small-gradient premise. Integrate upper bounds at unknown proper distance.
    with ctx.workprec(112):
        for f, p0, c0, k, *_ in d.settings():
            calibration = arb("0 +/- 1e-8")
            p, c = arb(p0) + calibration, arb(c0) + calibration
            bands = [arb(x) + calibration for x in k]
            alphas = []
            for x in bands[:2]:
                w, v, _ = ray(x, p, c, arb(0))
                alphas.append(w / ((x + arb.pi()) * v))
            L = arb("-0.7745967 +/- 0.0021")
            gamma = L * 4 / (alphas[0] - alphas[1])
            # Uniform corridor also covers the launch gradient changing by 1/2.
            corridor = arb("-145.5 +/- 1.5") if f == -1 else arb("-48 +/- 1")
            assert corridor.contains(gamma + arb("0 +/- 0.5"))
            upper = arb(0)
            dx = arb("0.0011") / 64
            for j in range(64):
                z = (j + arb("0.5 +/- 0.5")) * dx * corridor
                offset = arb("0 +/- 1e-6")
                gap = (
                    ray(bands[0], p, c, z, offset)[2]
                    - ray(bands[1], p, c, z, offset)[2]
                )
                upper += max(0, gap.upper()) * dx
            assert upper < arb("0.00226")


def test_blank_clock_independent_enclosure():
    # Integrate all bins with interval bounds on the de Sitter control.
    with ctx.workprec(112):
        for f, p0, c0, k, *_ in d.settings():
            dx = arb("0.001") / 32
            observed = arb(0)
            for j in range(32):
                x = (j + arb("0.5 +/- 0.5")) * dx
                z = (x.cos() - x.sin() / arb(15).sqrt()).log()
                observed += dx * (
                    ray(arb(k[0]), arb(p0), arb(c0), z)[2]
                    - ray(arb(k[1]), arb(p0), arb(c0), z)[2]
                )
            assert observed > arb("0.00301")
