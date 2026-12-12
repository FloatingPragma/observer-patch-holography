"""Tests independent of the fit-free temporal and angular integral."""

import json
from math import cos, cosh, exp, pi, sin, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import iv

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.free_images.differential import (
    compare as c,
)


def test_angular_images_and_tail_against_heat_modes():
    p = 6 / 5
    for r, b in ((144, 24), (144, 48), c.TRIAL[:2]):
        theta = np.arctan2(sqrt(3) * b, 2 * r - b)
        delta = pi - 2 * theta
        for z in (0.03, 0.7, 3.0):
            direct = exp(z * cos(delta)) + exp(z * cos(delta - 2 * pi / p))

            def tail(u):
                return (
                    -p
                    / (2 * pi)
                    * exp(-z * cosh(u))
                    * sum(
                        sin(q) / (cosh(p * u) - cos(q))
                        for q in (p * (pi + delta), p * (pi - delta))
                    )
                )

            excess = quad(tail, 0, 12, epsabs=1e-13, epsrel=1e-13)[0]
            angular = p * (
                iv(0, z)
                + 2 * sum(iv(p * k, z) * cos(p * k * delta) for k in range(1, 70))
            )
            assert excess < 0
            assert abs(direct + excess - angular) < 5e-13
        assert abs(c.prediction(theta, 32) - c.prediction(theta, 96)) < 1e-12


def test_primitive_with_impulse_and_general_receiver():
    D = np.array([[3, -1, -1, -1], [-1, 2, -1, 0], [-1, -1, 2, 0], [-1, 0, 0, 1]]) / 9
    identity = np.eye(4)
    v = np.linalg.eigh(D)
    omega = 2 * np.arcsin(np.sqrt(np.maximum(v.eigenvalues, 0)) / 2)
    old = f = identity
    magnetic = []
    for n in range(1, 37):
        old, f = f, (2 * identity - D) @ f - old
        magnetic.append(3 * (f - old))
        primitive = sum((n - i) * b / 3 for i, b in enumerate(magnetic, 1))
        # sinc covers the zero mode.
        sine = (
            v.eigenvectors
            @ np.diag(n * np.sinc(n * omega / pi) / np.sinc(omega / pi))
            @ v.eigenvectors.T
        )
        np.testing.assert_allclose(primitive + n * identity, sine, atol=2e-12, rtol=0)


def test_held_signed_transfers():
    with np.load(c.HERE / "held.npz") as bank:
        raw = bank["ports"]
    report = c.run(raw)
    c.check(report, json.loads((c.HERE / "readings.json").read_text()))
    z = report["held"]
    assert abs(z["predicted_gap"]) < 0.04
    assert z["plus"]["marks"][0] == z["minus"]["marks"][0]
    assert z["lag"] > 10
    for row in report["development"] + [z]:
        extra = row["diffracted"]
        assert abs(extra["times"][0] - row["predicted_apex"]) + extra["time_error"] < 4
        assert (
            abs(extra["bearing"] - row["predicted_bearing"]) + extra["angle_error"] < 2
        )
        assert (
            abs(row["split"] - 30)
            + sum(row[k]["angle_error"] for k in ("plus", "minus"))
            < 3
        )
        assert abs(row["split_from_gap_gradient"] - 30) < 3
        assert abs(row["score"] - row["cone"]) + row["rounding_bound"] < 0.05 * abs(
            row["cone"]
        )
        assert row["null"] is None
        assert abs(row["delayed_plus_control_bearing"]) < 1e-9
        lo, hi = row["hand"]["interval"]
        assert lo < row["hand"]["stop"] - row["hand"]["start"] < hi
    # A common one-appointment translation of all three receiver records
    # leaves the signed intervals and bearings unchanged.
    shifted = np.pad(raw[:, :-1], ((0, 0), (1, 0), (0, 0)))
    changed = c.case(*c.TRIAL[:2], shifted)
    for k in ("split", "signed_gap", "lag", "split_from_gap_gradient"):
        assert abs(changed[k] - z[k]) < 1e-11


def test_weak_lapse_sensitivity_by_direct_chord_integral():
    record = json.loads((c.HERE / "readings.json").read_text())
    for row in record["development"] + [record["held"]]:
        r, b = row["ring"], row["offset"]
        radius = sqrt(r * r - r * b + b * b)

        def integrate(length):
            impact2 = radius**2 - (length / 2) ** 2
            return quad(
                lambda s: (1 / sqrt(s**2 + impact2) - 1 / radius) / c.C,
                -length / 2,
                length / 2,
                epsabs=1e-12,
            )[0]

        derivative = integrate(2 * r - b) - integrate(sqrt(3) * r)
        assert abs(row["test_lapse_derivative"] - derivative) < 1e-11
        assert derivative * row["predicted_gap"] > 0
