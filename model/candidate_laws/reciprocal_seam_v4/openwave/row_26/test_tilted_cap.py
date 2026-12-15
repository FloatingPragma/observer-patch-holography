"""Test the tilted caps in both coordinate systems using independent volume integrals."""

from fractions import Fraction as F
import json
from math import comb, pi, sqrt
import numpy as np
import pytest

from . import tilted_cap as t


@pytest.fixture(scope="module")
def calibration():
    calibration = json.loads(t.h.OUT.read_bytes())
    table = json.loads(t.OUT.read_bytes())
    assert table["group"] == calibration["group"]
    fresh = t.report()

    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, list):
            for i, j in zip(x, y, strict=True):
                compare(i, j)
        elif x is None or isinstance(x, str):
            assert x == y
        else:
            np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)

    compare(fresh, table)
    return calibration, fresh


def integrals(a, v, star, sigma):
    """Curved slice directly in the embedding, flat ball via canonical energy."""
    z, w = np.polynomial.legendre.leggauss(20)
    g = 1 / sqrt(1 - v * v)
    x = (z[:, None] + 1) * a / 2
    r = z[None, :]
    q = np.sqrt(1 - x * x)
    a0 = star / (q - g * v * x * r)
    # Parallel and mean squared orthogonal coordinates on an ambient sphere.
    parallel = a0 * g * x * r
    transverse2 = a0**2 * x**2 * (1 - r * r) / 2
    p = 1 + sigma * (parallel**2 - transverse2)
    # dA=A²g/star and dX=A(gv+gX/star) along the constant embedding normal.
    time = a0**2 * g / star
    mixed = a0 * g * (v * parallel + (parallel**2 - transverse2) / star)
    square = (a0 * g) ** 2 * ((v + parallel / star) ** 2 - transverse2 / star**2)
    density = sigma * a0**2 * (4 * time * mixed - a0 * square) / 3
    extra = -12 * a0 * p * time**2 - sigma * (
        16 * a0**2 * time * mixed + 2 * a0**3 * square
    )
    volume = pi * a * w[:, None] * w[None, :] * x * x / q
    kernel = volume * (q - sqrt(1 - a * a)) / a
    # Independent flat-ball integral from the two canonical gradients and U.
    m = star * sqrt(1 - a * a) / (1 - (g * a) ** 2)
    u = (g * a) ** 2
    radius = a * star / sqrt(1 - u)
    v /= sqrt(1 - a * a)
    g = 1 / sqrt(1 - v * v)
    y = (z[:, None] + 1) * radius / 2
    dt = m + g * v * y * r
    at = v * u * m + g * y * r
    psi2 = dt * (1 + sigma * (at**2 - y * y * (1 - r * r) / 2))
    canonical = 2 * sigma * g * g * v * at
    h = ((radius**2 - y * y) * canonical + psi2) / (2 * radius)
    entropy = 2 * pi * pi * radius * np.sum(w[:, None] * w[None, :] * y * y * h)
    return 2 * pi * np.sum(kernel * density), np.sum(kernel * extra), entropy


def test_boosted_profiles_and_support(calibration):
    c, fresh = calibration
    frame = np.asarray(c["flat_frame"])
    star = c["gain_coefficients"][0] / 2
    for entry in fresh["comparisons"]:
        a, v = entry["radius"], entry["speed"]
        g = 1 / sqrt(1 - v * v)
        for i, sigma in enumerate((1, -1)):
            first, last = entry["original_tips"][i]
            for j, point in zip((-1, 1), (first, last), strict=True):
                A = star * sqrt(1 - a * a) / (1 - j * g * a)
                np.testing.assert_allclose(point @ c["gain_coefficients"], A)
                np.testing.assert_allclose(
                    point @ frame[i + 1],
                    j * g * v * a * A / sqrt(1 - a * a),
                    atol=1e-14,
                )
            if not entry["in_plateau"]:
                assert entry["forecast"] is None and entry["plateau_margin"] < 0
                with pytest.raises(ValueError):
                    t.slopes(entry)
                continue
            assert entry["plateau_margin"] > 4 / 160
            b, _, y = integrals(a, v, star, sigma)
            assert b == pytest.approx(
                entry["forecast"]["weighted_stress_xy"][i], abs=1e-13
            )
            assert y == pytest.approx(entry["forecast"]["entropy_xy"][i], abs=1e-13)
        if entry["in_plateau"] and v:
            assert (
                entry["forecast"]["half_bulk"] < 0 < entry["forecast"]["half_entropy"]
            )
    assert fresh["comparisons"][0]["forecast"]["half_bulk"] == 0


def test_match_and_balance(calibration):
    c, data = calibration
    m = data["matched"]
    star = c["gain_coefficients"][0] / 2
    x, y = m["x"], m["y"]
    for p, sigma in ((x, 1), (y, -1)):
        b, h, _ = integrals(m["radius"], p["v"], star, sigma)
        assert b == pytest.approx(p["bulk"], abs=1e-13)
        assert h == pytest.approx(p["H"], abs=1e-13)
    assert abs(y["H"] - x["H"]) < 1e-14
    assert m["unmatched_gap"] > 2e-5
    assert m["stress_y_minus_x"] > 1.68e-5
    assert m["stationarity_per_c0_y_minus_x"] == pytest.approx(
        -2 * pi * (y["B"] - x["B"]), abs=1e-14
    )


def normalized(s, sign, star2):
    """Integrate H/(4π A★³ q) by the first twelve coefficients of both series."""
    a = F(1, 8)
    k = 1 + s

    def part(power, coeff):
        # For a monomial r^p the integrated and boundary terms differ by −p/(p+3).
        return sum(
            -comb(power + j - 1, j) * k**j * c * a ** (p + 2) * p / (p + 3)
            for j in range(12)
            for d, c in enumerate(coeff)
            if (p := 2 * j + 2 * d)
        )

    return part(2, [1]) + sign * s * star2 / 3 * part(4, [0, 1, 5 * k])


def test_bracket(calibration):
    c, _ = calibration
    # Both tails dominated by the series with power 4 at kr²<.026.
    tail = comb(15, 3) * F(26, 1000) ** 12 / (1 - F(16 * 26, 13 * 1000))
    assert 8 * F(1, 8) ** 2 * tail < F(1, 10**15)
    assert 0.263 < (c["gain_coefficients"][0] / 2) ** 2 < 0.265
    for star2 in (F(263, 1000), F(265, 1000)):
        x = normalized(F(54, 100), 1, star2)
        assert normalized(F(59, 100), -1, star2) - x > F(2, 10**6)
        assert normalized(F(62, 100), -1, star2) - x < -F(3, 10**6)
    # Full y bracket, with s=v²/(1-v²), and the chosen x value.
    alpha, *b = c["gain_coefficients"]
    assert alpha < 1.028 and np.linalg.norm(b) < 0.237
    assert 0.512 < alpha / 2 < 0.514
    assert 0.992 < sqrt(1 - 1 / 64) and sqrt(1.62) / 8 < 0.16
    delta = 0.514 * (0.16 + 0.008) / 0.84
    sideways = sqrt(0.62) / 8 * 0.514 / 0.84
    assert (1.028 + 0.237) * delta + sideways < 0.2
    assert (
        8 * 3.14**2 / 45 * (0.512 / 8) ** 4 * (0.512 * 0.992) * (0.54 + 0.59) * 0.896
        > 1.5e-5
    )
