"""Check the cap bound and the price of its conditional exception."""

import json
from math import asin, cos, pi, sin, sqrt

import numpy as np
import pytest
from flint import ctx

from ..echo.test_echo import compare
from . import cap, runs


def test_on_records():
    r = cap.report()
    compare(r, json.loads((runs.HERE / "cap.json").read_bytes()))
    assert sum(r["records"]["hands"].values()) == 2448
    assert sum(r["records"]["transfers"].values()) == 7488
    assert r["ceiling"]["total_upper"] < 5.913
    assert r["ceiling"]["radius_ratio_needed"] > 1.0135
    assert r["example"]["lower_sum"] > 1.02
    assert r["example"]["equal_lapse"] < 0.71
    assert r["example"]["duration"] == pytest.approx(1.0)
    assert r["example"]["maximum_u"] < 0.6
    assert cap.duration(0.125) > 1.04


def test_radial_inequality():
    with ctx.workprec(128):
        certificate = cap.radial_bounds()
    for row in certificate["bins"]:
        for x in np.linspace(*row["x"], 71):
            newest = asin(x * sin(0.4 * pi))
            for q in [0.1, 0.5, 0.9, 1]:
                w = q * newest
                A = 2 * asin(sin(w / 2) / x)
                assert A * A - (w / x) ** 2 <= row["g_upper"]
                # Gradient normalization in optical coordinates.
                b = sqrt(1 - x * x)
                for r in np.linspace(asin(x) - 0.99 * w, asin(x), 11):
                    v = (cos(w) - b * cos(r)) / (x * sin(r))
                    dv_dt = -sin(w) / (x * sin(r))
                    dv_dr = (b - cos(w) * cos(r)) / (x * sin(r) ** 2)
                    assert (dv_dt**2 - dv_dr**2) * sin(r) ** 2 == pytest.approx(
                        1 - v * v, abs=1e-12
                    )


def test_source_required():
    # Independent Einstein equations in proper radial gauge. Differentiate the
    # lapse and area radius by complex step and centred differences.
    a = 1.9 / sqrt(3)

    def lapse(r):
        return np.sqrt(20 * np.cos(r) - 9)

    def radius(r):
        return a * lapse(r) * np.sin(r)

    def derivative(f, r):
        return f(r + 1e-18j).imag / 1e-18 / (a * lapse(r))

    def second(f, r):
        return (
            (derivative(f, r + 1e-6) - derivative(f, r - 1e-6)) / 2e-6 / (a * lapse(r))
        )

    for r in np.linspace(0.05, pi / 3, 41):
        n, z = lapse(r), radius(r)
        p = derivative(lapse, r) / n
        d, d2 = derivative(radius, r), second(radius, r)
        k = (1 - d * d) / z**2
        seen = (a * n) ** 2 * np.array(
            [
                k - 2 * d2 / z,
                -k + 2 * p * d / z,
                d2 / z + p * d / z + second(lapse, r) / n,
            ]
        )
        u = cos(r)
        y = 10 / n**2
        v = 3 * y * y * sin(r) ** 2
        rho, pr, pt = seen
        np.testing.assert_allclose(
            seen,
            [3 + 6 * y * u + v, -1 - 4 * y * u + v, -1 - 4 * y * u - v],
            rtol=1e-7,
            atol=1e-7,
        )
        assert rho > max(abs(pr), abs(pt))
        assert rho + pr + 2 * pt < 0
    assert derivative(radius, pi / 3) == pytest.approx(-7)
