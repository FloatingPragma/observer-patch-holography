"""Independent tests of the comparisons and their geometric calibration."""

import json
from math import asin, atanh, cosh, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh

from ..echoport import echo
from ..journey.test_readings import assert_same
from . import balls as b
from . import report as d
from . import sky as s


def read(key):
    return json.loads(Path(__file__).with_name(key + ".json").read_text())


def test_receipts():
    assert_same(s.run(), read("sky"))
    assert_same(b.run(), read("balls"))
    assert_same(d.run(), read("report"))
    assert d.ready((2, 1))[2][2] == -1
    assert all(v[1::2] == [0] * 3 for v in read("report")["transcripts"])


def test_discrimination():
    # The extremal likelihood ratios are generalized eigenvalues.
    def matrix(w):
        return (s.EYE + np.einsum("i,ijk->jk", w, s.PAULI)) / 2

    rng = np.random.default_rng(23)
    for _ in range(50):
        u, v, h = rng.normal(size=(3, 3))
        u *= rng.uniform(0.1, 0.89) / np.linalg.norm(u)
        v *= rng.uniform(0.1, 0.89) / np.linalg.norm(v)
        lo, hi = eigvalsh(matrix(u), matrix(v))
        assert (
            abs(cosh(log(hi / lo) / 2) - (1 - u @ v) / sqrt((1 - u @ u) * (1 - v @ v)))
            < 1e-12
        )
        opt = np.linalg.solve(np.eye(3) - np.outer(u, u), h)
        unit = opt / np.linalg.norm(opt)
        target = h @ h + (h @ u) ** 2 / (1 - u @ u)
        assert abs((h @ unit) ** 2 / (1 - (u @ unit) ** 2) - target) < 1e-12
        rays = rng.normal(size=(200, 3))
        rays /= np.linalg.norm(rays, axis=1)[:, None]
        assert np.max((rays @ h) ** 2 / (1 - (rays @ u) ** 2)) <= target + 1e-13


def test_spherical_survey():
    rows = read("balls")["trials_by_radius"]
    detector = read("report")
    for row, response in zip(rows, detector["records"], strict=True):
        r, q = row["radius"], row["q"]

        def shell(y, q=q):
            return 4 * pi * q**1.5 * np.tanh(y) ** 2 / cosh(y)

        assert abs(quad(shell, 0, atanh(r))[0] - row["volume"]) < 2e-12
        assert abs(row["area"] - 4 * pi * response["native_return"]) < 1e-12
        assert response["ungated_return"] > response["native_return"] + 0.04
        assert abs(response["inferred_exterior"] - q) < 0.002
        assert abs(response["clock_prediction"] - response["native_return"]) < 0.002
        assert (
            abs(np.array(response["counts"]) / d.N - response["receiver"]).max()
            < 0.0008
        )
        assert abs(response["deficit"] - row["sum_deficit"]) < 1e-12
        assert abs(row["S"] - response["entropy"]) < 1e-12
        assert abs(row["C"] - response["exterior_nats"]) < 1e-12
        z, w = echo.exact(row["word"])
        assert abs(r - float(z)) < 1e-12
        assert abs(row["marked"] - float(w)) < 1e-12
    assert abs(detector["records"][1]["ungated_return"] - 25 / 64) < 1e-12
    assert abs(rows[1]["marked"] - 5 / 16) < 1e-12


def test_fixed_volume_matter_and_curvature():
    q = 0.5
    for r in (0.15, 0.3, 19 / 32, 0.75, 7 / 8):
        c = asin(r)
        phi = b.weight(c)
        assert phi > 0
        V = b.volume(q, c)

        def sample(x, V=V, r=r):
            # Use χ as independent argument, solve the volume for p.
            f = (V / (2 * pi * b.cap(x))) ** (2 / 3)
            a = f * sin(x) ** 2
            t = (1 + a - q * r * r) / 2
            bulk = -t * log(t) - (1 - t) * log((1 - t) / 4)
            return np.array([1 - f, bulk, 4 * pi * a])

        z = sample(c + 1e-6) - sample(c - 1e-6)
        assert abs((z[1] + log(2) * z[2] / (4 * pi)) / z[0]) < 2e-8
        assert abs(z[1] / z[0] - log(2) * phi) < 2e-8
        kernel = b.slope(r)["W_integral"]
        assert abs((3 / q**2) * kernel - 4 * pi * phi) < 1e-12
        assert (
            abs(2 * pi * kernel * 3 * log(2) / (8 * pi**2 * q**2) - log(2) * phi)
            < 1e-12
        )
    # Equal-visibility mixing can fail without retaining the setting.
    assert (0.5**2 + 1**2) / 2 - 0.75**2 == 1 / 16
    short = [b.weight(0.02 / 2**i) / (0.02 / 2**i) ** 4 for i in range(3)]
    assert max(abs(x - 1 / 5) for x in short) < 0.00002


def test_simultaneous_intervals():
    """Independent rectangular bounds on the two angular slopes and r.

    Only use the observed bright coordinate for each complementary launch.
    Its opposite is identically dark, and d P(blank)/du = 0 by design.
    """
    doc = read("balls")
    n = doc["trials"]
    eps = 0.0008
    rows = doc["trials_by_radius"]
    assert 2 * 110 * np.exp(-2 * n * eps**2) < 6e-17
    previous = np.inf
    for row in rows:
        limits = []
        for e in (-eps, eps):
            values = []
            for axis in "XY":
                mid, plus, minus = np.array(row["angular"][axis]["counts"]) / n
                assert plus[1] == minus[0] == 0
                values.append(
                    (
                        (plus[0] + e) ** 2 / (mid[0] - e)
                        + (minus[1] + e) ** 2 / (mid[1] - e)
                    )
                    / 4
                )
            q = sqrt(np.prod(values))
            p, m, _ = np.array(row["angular"]["Z"]["counts"][0]) / n
            r = (p - m + 2 * e) / (p + m)
            limits.append((4 * pi * q * r**2, b.volume(q, asin(r))))
        (low, vlow), (high, vhigh) = limits
        assert low < row["area"] < high < previous
        assert vlow < rows[1]["volume"] < vhigh
        assert low / (4 * pi) - eps < row["return_count"] / n < high / (4 * pi) + eps
        previous = low
