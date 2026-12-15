"""Independent response, interval, fit and control checks for the eight comparisons."""

import json
from math import log, sqrt

import numpy as np
import pytest
import sympy as sp
from numpy.polynomial.legendre import leggauss

from . import four_signals as s


@pytest.fixture(scope="module")
def receipt():
    return s.report()


def test_two_field_response(receipt):
    actual = receipt["responses"]
    stored = json.loads(s.OUT.read_text())["responses"]
    assert actual["manifest_sha256"] == stored["manifest_sha256"]
    assert actual["group"] == 4077605815
    t = actual["trials"]
    d = 1 / 8
    x = s.places(split=d)
    gap = (sqrt(59 / 32) - sqrt(43 / 32)) * s.STEP * s.CENTER
    for name, expected in (
        ("common", s.places()),
        ("split", x),
        ("shuffled", x.mean(axis=1, keepdims=True).repeat(2, axis=1)),
    ):
        for pair, obs in t[name]["pairs"].items():
            np.testing.assert_allclose(obs["coordinates"], expected, atol=1e-11, rtol=0)
            np.testing.assert_allclose(obs["held24"], t[name]["rates24"], atol=1e-12)
            np.testing.assert_allclose(
                obs["rates"],
                stored["trials"][name]["pairs"][pair]["rates"],
                atol=1e-12,
                rtol=0,
            )
            assert obs["gap_error_gain"] < 2800
            # Diagonalize the two launch differences in the calibrated difference modes.
            for j in range(4):
                for i in range(4):
                    z = []
                    for a, b in zip(expected[i], expected[4 + j], strict=True):
                        rho = s.DIRECTIONS[i] * (s.prepare(a) - s.prepare(b))
                        z.append(4 * np.linalg.eigvalsh(s.h.r.Q.T @ rho @ s.h.r.Q)[0])
                    assert min(z) == pytest.approx(obs["gap"][i][j], abs=1e-11)
        assert (
            max(abs(y) for row in t[name]["pairs"]["02"]["gap"][:3] for y in row)
            < 1e-11
        )
    for pair in ("02", "45"):
        assert np.max(abs(np.array(t["common"]["pairs"][pair]["gap"]))) < 1e-11
        y = t["split"]["pairs"][pair]
        np.testing.assert_allclose(y["gap"][3], [0, 0, 0, gap], atol=1e-11)
        z = t["shuffled"]["pairs"][pair]
        assert min(z["gap"][3]) > 9e-5
        assert np.max(abs(np.array(y["rates"]) - z["rates"])) > 3e-5


def test_rank_and_moves():
    # A common translation and scale drop out of the Jacobian rank.
    x = sp.Matrix(
        [
            [-1, 0, 0, 0],
            [1, 0, 0, 0],
            [-5, -3, 0, 0],
            [5, 3, 0, 0],
            [0, 0, 1, 0],
            [0, 0, -1, 0],
            [0, 0, 0, 1],
            [0, 0, 0, -1],
        ]
    )
    x[2:4, :] = x[2:4, :] / 4
    g = sp.diag(-1, 1, 1, 1)
    j = sp.zeros(16, 32)
    for i in range(4):
        for k in range(4, 8):
            y = x.row(i) - x.row(k)
            assert (y * g * y.T)[0] == 0
            j[4 * i + k - 4, 4 * i : 4 * i + 4] = y * g
            j[4 * i + k - 4, 4 * k : 4 * k + 4] = -y * g
    assert j[:15, :].rank() == 15
    assert j.T.nullspace() == [sp.Matrix(s.WEIGHTS.flatten().tolist())]
    np.testing.assert_allclose(
        s.jacobian(s.places()[:, 0]) / (2 * s.CENTER * s.STEP),
        np.array(j, float),
        atol=1e-13,
    )


def test_flights_and_support(receipt):
    t, w = leggauss(32)
    z = (1 + t[:, None]) / 2
    stored = json.loads(s.OUT.read_text())
    for a, b in zip(receipt["forecasts"], stored["forecasts"], strict=True):
        x = np.array(a["reference"])
        eps = a["step"]
        lo, hi = 1 - s.GAMMA * eps, 1 + s.GAMMA * eps
        u, v = s.RAD - eps, s.RAD + eps
        assert 0.25 < u / hi < v / lo < 0.5
        assert (
            -0.2
            < log(2 * s.CENTER * sqrt(lo * lo - v * v))
            < log(2 * s.CENTER * sqrt(hi * hi - u * u))
            < 0.13
        )
        for i, p in enumerate(x[:4]):
            for k, q in enumerate(x[4:]):
                chord = p + z * (q - p)
                dt = (
                    2
                    * (w @ (chord[:, 0] / np.linalg.norm(chord[:, 1:], axis=1)))
                    * (q[0] - p[0]) ** 2
                )
                assert a["interval_slopes"][i][k] == pytest.approx(dt, rel=2e-12)
        assert a["contrast"] == pytest.approx(b["contrast"], rel=1e-9)
        assert a["rank"] == 15
        np.testing.assert_allclose(
            a["moved_residuals"], [0.0] * 15 + [a["contrast"]], atol=2e-13
        )
        assert a["contrast"] / eps**4 == pytest.approx(
            -8 * s.CENTER**2 * s.SPEED**2 / s.RAD**3, rel=0.005
        )
    assert abs(receipt["rotated"]["contrast"]) < 1e-13
    a, b = receipt["pulses"]
    assert a["eta_arrival_slope"] == pytest.approx(-0.00355601387, rel=1e-7)
    assert b["eta_arrival_slope"] == pytest.approx(2 * a["eta_arrival_slope"])
    assert receipt["recorded_light_contrast"] is receipt["physical_coupling"] is None


def test_exact_coordinate_change():
    # w=|r|/m, u=log(2m), x areal radius.
    w, mu, du, dw = sp.symbols("w mu du dw", positive=True)
    a = mu / (2 * w)
    h = (1 - a) / (1 + a)
    x = w * (1 + a) ** 2
    dx = sp.diff(x, w) * dw
    f = 1 - 2 * mu / x - x * x
    assert sp.cancel(h * h - x * x - f) == 0
    radial = -(h**2) * du**2 + (1 + a) ** 4 * (dw + w * du) ** 2
    assert sp.cancel(radial - (-f * du**2 + 2 * x * du * dx / h + dx**2 / h**2)) == 0
    assert sp.diff((1 + a) ** 2 / h, mu).subs(mu, 0) == 2 / w
