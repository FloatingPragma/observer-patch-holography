"""Test crossings, the affine reconstruction, and independent entropy predictions."""

import json
from math import asin, atanh, cos, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad

from ..journey.test_readings import assert_same
from . import join as j
from . import precision
from . import relay as r


def test_arithmetic_and_joint_counts():
    d = json.loads((r.HERE / "join.json").read_text())
    assert_same(j.run(), d)
    src = j.journal.source()
    for name, trace in d["traces"].items():
        labels = src["held"][name]["cells"]
        visits = np.zeros(j.B - 1, dtype=np.int64)
        for label, records in enumerate(trace["paths"]):
            assert len(records) == j.B - 1 and records[0][2] == 0
            for i, (out, wait, back, failed) in enumerate(records, 1):
                assert failed > out + wait + back
                visits[i - 1] += out + wait + back
                returning = records[i][2] if i != j.B - 1 else 0
                launch = sum(
                    c["offered"][label]
                    for m, c in zip(j.START, labels, strict=True)
                    if m <= i
                )
                assert out - returning == launch
        for i, p in enumerate(trace["probes"]):
            assert sum(p["answers"]) == d["reference_tickets"][i] + visits[i]
            assert sum(p["answers"][:2]) == sum(p["gate"][:2]) + p["base"] + p["free"]


def test_metric_independent_spatial_integral():
    # Compare direct quadrature of the reconstructed field, at non-grid cuts.
    grid = [r.coordinate(r.N, i) for i in range(1, j.B + 1)]

    def f(u):
        return -2 / np.tan(2 * u)

    x = np.arcsin(grid)
    for linear in (True, False):
        h = np.cos(x) * np.sin(7 * x)

        def rate(u, linear=linear, h=h):
            if linear:
                return np.interp(u, x, h)
            return np.cos(u) * np.interp(f(u), f(x), h / np.cos(x))

        for R in (0.3333, 0.75, 0.875, 0.941):
            rim = asin(R)
            ell = quad(rate, 0, rim, points=x[x < rim])[0]
            v = quad(
                lambda u, rate=rate: rate(u) * sin(u) ** 2, 0, rim, points=x[x < rim]
            )[0]
            N = cos(rim)
            got = j.integrate(grid, h, R, linear)
            assert (
                np.max(
                    abs(
                        got
                        - [
                            ell - rate(rim) * R / N,
                            3 * v * N / R - R**2 * rate(rim),
                            R**2 * ell - 3 * v,
                        ]
                    )
                )
                < 1e-11
            )
    # Add a pure coordinate shift. Every physical length and area is unchanged.
    assert np.max(abs(j.integrate(grid, np.cos(x), 0.76))) < 1e-12


def test_structural_area_and_lengths():
    a = r.relay(j.N)
    dim = j.B - 1
    G = np.linalg.inv(np.eye(dim) - a["q"][:dim, :dim])
    grid = [r.coordinate(j.N, s) for s in range(1, j.B + 1)]
    scale = sin(pi / j.N) / (pi / j.N)
    K = G * a["loss"] / a["bulk"][:dim] / r.K
    for R in (1 / 3, 0.6, 0.75, 0.875, 63 / 65):
        for station, profile in enumerate(K):
            h = np.r_[profile, 0] * np.sqrt(1 - np.square(grid))
            ell, C, V = j.integrate(grid, h, R)
            pred = r.red.gap(grid[station], R) if grid[station] < R else 0.0
            assert abs(C - scale * pred) < 1e-11
            assert ell >= -1e-11 and V >= -1e-11

    def J(x):
        n = sqrt(1 - x * x)
        return 1 / n - atanh(n)

    measured = json.loads((r.HERE / "precision.json").read_text())
    assert_same(precision.run(), measured)
    for x, m in zip(measured["distances"], [0.5, 0.0], strict=True):
        lo, hi = x["between"]
        assert abs(x["contrast"] - m * scale * (J(hi) - J(lo))) < x["total"]
    for x in measured["bounds"]:
        assert x["slope"][1] > x["bounds"][1]["total"]
        assert x["slope"][2] > x["bounds"][2]["total"]
        assert abs(x["journal_minus_area"]) <= x["comparison_width"]
        assert abs(x["entropy_from_area"] - log(2) * x["slope"][1]) < 1e-13
    assert measured["exception"] < 1e-10
