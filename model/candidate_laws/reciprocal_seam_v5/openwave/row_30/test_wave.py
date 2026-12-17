"""Independent contact formula, detector inversion and finite precision controls."""

import json
from math import acos, cos, hypot, pi, sin, sqrt

import numpy as np
import pytest

from . import wave as w


@pytest.fixture(scope="module")
def record():
    return w.report()


def test_replay(record):
    def check(a, b):
        if isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                check(x, y)
        elif isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                check(a[key], b[key])
        elif isinstance(a, float):
            np.testing.assert_allclose(a, b, atol=1e-11, rtol=0)
        else:
            assert a == b

    check(record, json.loads(w.OUT.read_text()))


def block(f):
    d = (2 * f + 3) / 72
    g = pi / 4
    t = hypot(g, d)
    return d, cos(t) + 1j * d * sin(t) / t, g * sin(t) / t


def test_registered_visits(record):
    p = record["registration"]
    assert p["positions"][9] == p["positions"][10] == p["positions"][11]
    assert p["homes"][w.SENSOR] == 1597150790
    for a in record["arms"]:
        f = a["field"]
        p = block(f)[2] ** 2
        end = block(3 + 4 * f)[2] ** 2
        for j, (_, n, r) in enumerate(a["echoes"], 1):
            assert n == 3 * j + 1
            assert r > 2.3e-7
            reference = end**2 * p ** (2 * j - 2) * (1 - p if j < 11 else 1)
            assert r == pytest.approx(reference, rel=1e-11, abs=0)


def analytic(f, k):
    """Infinite interior only. Predict all 18 finite-guide detector proportions."""
    d, a, b = block(f)
    x = np.array(
        [[a * np.exp(1j * d), 1j * b], [1j * b, (a * np.exp(1j * d)).conjugate()]]
    )
    y = np.array(
        [[a, -1j * b * np.exp(-1j * k)], [-1j * b * np.exp(1j * k), a.conjugate()]]
    )
    z = np.array([[1, 1, sqrt(2)], [1, 1j, 0]]) / sqrt(2)
    rows = []
    for _ in range(3):
        z = y @ z
        rows.extend([abs((y.conj().T @ z)[0]) ** 2 / 6, abs(z[0]) ** 2 / 6])
        z = x @ z
    return rows


def test_same_mode_on_sharp_inputs_and_three_rays(record):
    assert record["neutral"] == pytest.approx([0.25, 0.0625])
    for a in record["arms"]:
        d, x, b = block(a["field"])
        assert a["hop"] == pytest.approx(b * b, rel=1e-12)
        assert cos(a["gap"]) == pytest.approx(
            (np.exp(1j * d) * x * x).real + b * b, abs=1e-13
        )
        assert a["skip_wait_gap"] < 0.73 * a["gap"]
        for m in a["measurements"]:
            k = m["launch"]
            np.testing.assert_allclose(
                m["rates"], analytic(a["field"], k), rtol=0, atol=1e-13
            )
            assert abs(k - m["k"]) < 1e-13
            assert abs(m["omega"] - m["discrete"]) < 1e-13
            p, q, r = w.frames(m["rates"])
            rot = np.linalg.solve(q, r)
            np.testing.assert_allclose(p @ rot, q, atol=1e-12)
            np.testing.assert_allclose(rot.T @ rot, np.eye(3), atol=1e-12)
            assert np.linalg.det(rot) == pytest.approx(1)
            assert np.linalg.svd(q, compute_uv=False).min() > 0.999
        for control in ("marked", "field_only"):
            assert abs(w.signed(a[control])) < 1e-12
            assert abs(np.linalg.det(w.frames(a[control])[1])) < 0.063


def test_non_fitted_prediction_with_uniform_absolute_error(record):
    e = w.EPS
    # Bound raw frequency inversion and the calibration denominators separately.
    row = 12 * sqrt(3) * e
    perturb = hypot(sqrt(2) * row, 2 * row + row**2)
    assert perturb < 51 * e
    assert 2 * perturb / (0.999 - perturb) / sqrt(8) / cos(0.31) < 40 * e
    for a in record["arms"]:
        R, T = a["sharp"]
        lo = 1 - sqrt(R + e)
        hi = 1 - sqrt(R - e)
        assert 0.49969 < lo < hi < 0.5
        large = hi + sqrt(((1 - lo**2) ** 2 - (T - e)) / (8 * lo * (1 - lo)))
        small = lo + sqrt(((1 - hi**2) ** 2 - (T + e)) / (8 * hi * (1 - hi)))
        gap_lo, gap_hi = acos(large), acos(small)
        assert max(a["gap"] - gap_lo, gap_hi - a["gap"]) < 8e-8
        for m in a["measurements"]:
            k = abs(m["k"])
            omega = m["omega"]
            assert omega < 0.31 and abs(w.signed(m["rates"])) > 0.999
            lo = (omega - 40 * e) ** 2 / (
                gap_hi**2 + (0.5 + 2 * e) * (k + 40 * e) ** 2
            ) - 1
            hi = (omega + 40 * e) ** 2 / (
                gap_lo**2 + (0.5 - 2 * e) * max(0, k - 40 * e) ** 2
            ) - 1
            if k < 0.2:
                assert -0.00026 < lo <= hi < 0.00026
            else:
                assert hi < -0.0048


def test_whole_repeated_band(record):
    # H''=H'/2*(L(H)H' - L(t)), H=omega^2, t=k^2.
    # For u<.14, L(u²)=integral_0^1 x² sinc(ux) dx / sinc(u).
    rate_lo = 0.49969 * (1 - 0.1**2 / 6)
    rate_hi = 0.5 / (1 - 0.14**2 / 6)
    low = (1 - 0.14**2 / 6) / 3
    high = 1 / (3 * (1 - 0.14**2 / 6))
    assert -0.044 < rate_hi * (low * rate_lo - high) / 2
    assert rate_lo * (high * rate_hi - low) / 2 < -0.04
    for a in record["arms"]:
        p = a["hop"]
        d = a["gap"]
        assert 0.49969 < p < 0.5 and cos(d) - p * (1 - cos(0.1)) > cos(0.14)
        slope = p * d / sin(d) - 0.5
        tol = 0.00026
        # Lower quadratic is concave. Upper is greatest at clipped vertex.
        for x in (0, 0.01):
            assert slope * x - 0.022 * x * x > -tol * (d * d + 0.5 * x)
        x = min(0.01, max(0, (slope - 0.5 * tol) / 0.04))
        assert slope * x - 0.020 * x * x < tol * (d * d + 0.5 * x)
