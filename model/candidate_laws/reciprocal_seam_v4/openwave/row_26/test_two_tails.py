"""Check gain calibration, interior sign and sensitivity to shared triggers."""

import json
from itertools import product
import math

import numpy as np
import pytest
from mpmath import hyp2f1

from . import two_tails as t


@pytest.fixture(scope="module")
def record():
    out = t.report()

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                check(x, y)
        elif isinstance(a, float):
            assert a == pytest.approx(b, rel=3e-9, abs=5e-11)
        else:
            assert a == b

    check(out, json.loads(t.OUT.read_bytes()))
    return out


def test_tapes_and_clicks(record):
    p = json.loads(t.pair.OUT.read_bytes())
    assert record["manifest_sha256"] == p["manifest_sha256"]
    for field, row in zip((0, -1), record["panels"], strict=True):
        k = p["third"][str(field)]["columns"][1]
        np.testing.assert_allclose(row["coefficients"], k)
        np.testing.assert_allclose(row["clicks"], np.array([t.EARLY, t.LATE]) * k[0])
        for sig in row["signs"]:
            n = sig["lag"]
            assert n >= 4 and n % 2 == 0
            assert sig["max_abs_h_in_window"] < 1e-13
            assert sig["first_lag_h"] == pytest.approx(-1)
            assert abs(sig["normalized"]) < 1e-9
            assert sig["normalized"] == -sig["reversed"]
            # Compare the real channel against the central binomial coefficient.
            c = math.comb(n, n // 2) / 2**n
            h = -math.sin(t.TILT) * c**2 / (n - 1)
            norm = (
                2
                * sig["sweeps_per_unit"] ** 2
                * math.prod(row["clicks"])
                / record["reference_determinant"]
            )
            assert sig["tilted"] == pytest.approx(norm * h, abs=1e-10)
            assert sig["tilted"] < -0.88


def test_window_certificates(record):
    for row in record["panels"]:
        h = row["sectional"]
        for i, j in product((-1, 1), repeat=2):
            a = t.EARLY + i * t.WIDTH
            b = t.LATE + j * t.WIDTH
            assert (b - a) * min(t.CLOCKS) >= 2
            x = (
                h
                * (b - a) ** 2
                * record["reference_determinant"]
                / (4 * a * b * row["coefficients"][0] ** 2)
            )
            assert x <= row["upper_x"] + 1e-14
            for delta in np.linspace(-4, 4, 33):
                y = t.timelike_tail(delta, h, x)
                root = (
                    (0.25 - delta / h) ** 0.5
                    if delta <= h * 0.25
                    else 1j * math.sqrt(delta / h - 0.25)
                )
                alt = delta * complex(hyp2f1(1.5 + root, 1.5 - root, 2, -x))
                assert y == pytest.approx(alt, abs=1e-12)
                assert abs(y) >= abs(delta) * row["minimum_relative_signal"]
                assert y * delta >= 0
        # Minimal coupling with zero bare mass has a constant interior response.
        assert row["models"]["minimal"]["central_prediction"] == pytest.approx(-2 * h)
        assert row["models"]["conformal"]["central_prediction"] == 0
    with pytest.raises(ValueError):
        t.timelike_tail(10, 1, 0.11)


def test_one_panel_ambiguity_and_two_panel_fit(record):
    a, b = record["panels"]
    for model in ("matches_first_only", "opposite_shift"):
        assert a["models"][model]["central_prediction"] == 0
        assert b["models"][model]["absolute_window_floor"] > 0.98
    bounds = record["conditional_bounds"]
    assert bounds["abs_xi_shift"] < 0.00034
    assert bounds["abs_mass_coefficient"] < 0.0051
    for i, j in product((-1, 1), repeat=2):
        m2, shift = np.linalg.solve(
            [[1, p["scalar"]] for p in (a, b)],
            [i * a["conditional_error"], j * b["conditional_error"]],
        )
        assert abs(m2) <= bounds["abs_mass_coefficient"] + 1e-14
        assert abs(shift) <= bounds["abs_xi_shift"] + 1e-14
    with pytest.raises(ValueError):
        t.inversion([a, a])


def test_continuum_of_gains_and_quadratic_control(record):
    mix = record["mixture"]
    a, b = record["panels"]
    u, v = np.array([p["coefficients"] for p in (a, b)])
    poly = mix["scalar_polynomial"]
    assert poly[1] > 0 and poly[1] + 2 * poly[2] > 0
    for f in np.linspace(0, 1, 17):
        w = (1 - f) * u + f * v
        effect = np.einsum("i,ijk->jk", w, t.pair.r.PAULI)
        R = 12 * np.linalg.det(effect).real / record["reference_determinant"]
        assert np.polynomial.polynomial.polyval(f, poly) == pytest.approx(R)
        delta = (R - a["scalar"]) * (R - b["scalar"]) / 4
        if f in (0, 1):
            assert delta == pytest.approx(0)
        if f == 0.5:
            assert delta == pytest.approx(mix["mid_quadratic_shift"])
    assert mix["quadratic_mid_tail"] < -2.28


def test_common_or_independent_fields(record):
    mix = record["mixture"]
    # Derive all four rates from the signed calibration, without invoking triggers.
    w = np.array([p["coefficients"] for p in record["panels"]])
    first, last = [
        np.array([[m, 0, s * 3 / 16, 0] for s in (1, -1)]) @ w.T for m in (0.25, 0.75)
    ]
    np.testing.assert_allclose(first, mix["early_rates"])
    np.testing.assert_allclose(last, mix["late_rates"])
    actual = np.array(mix["common"]["joint"])
    delta = actual - np.array(mix["independent"]["joint"])
    np.testing.assert_allclose(
        delta,
        np.outer(first[:, 0] - first[:, 1], last[:, 0] - last[:, 1]) / 4,
        atol=1e-15,
    )
    assert np.linalg.det(actual) == pytest.approx(
        np.linalg.det(first) * np.linalg.det(last) / 4, abs=2e-20
    )
    assert mix["independent"]["cross_ratio"] == pytest.approx(1)
    assert mix["common"]["cross_ratio"] > 1.00042
    u = 5e-8
    assert actual.sum() * u + 2 * u * u < np.linalg.det(actual)
