"""Independent integrations of the first-contact readings on the complete chart."""

import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import expm
from scipy.special import roots_legendre

from ...runner import check
from . import first


def test_first():
    fixed = json.loads(Path(first.__file__).with_suffix(".json").read_bytes())
    check(first.read(), fixed)
    row = fixed["records"][1]["readings"]
    assert abs(row["strict"]["parked_home"] + 1 / 29) < 1e-13
    assert abs(row["strict"]["centre_only_home"]) < 1e-13
    assert abs(row["strict"]["signed_change"] - row["plus"]["signed_change"]) > 0.0013
    assert row["sharp"]["exchange_then_field"] < row["sharp"]["signed_change"] < 0
    assert all(
        abs(
            fixed["records"][0]["readings"][k]["lower_at_11"]
            - fixed["records"][2]["readings"][k]["lower_at_11"]
        )
        > 0.0008
        for k in ("sharp", "strict")
    )


def test_full_quadrature():
    # Adaptive integration on the Gaussian variable and ordinary quadrature
    # of the 2x2 propagator over the pulse. No derivative or analytic transfer.
    fixed = json.loads(Path(first.__file__).with_suffix(".json").read_bytes())
    times, weights = roots_legendre(12)
    arms = np.array([[1, 1 / sqrt(2)], [0, -1 / sqrt(2)]])

    def integrand(t):
        x = t * sqrt(fixed["variance"])
        h = np.diag([x**2, (x + 3) ** 2]) / 108 + np.array([[1, -1], [-1, 1]]) * pi / 4

        def changes(u):
            return abs((expm(-1j * u * h) @ arms)[1]) ** 2 - [0, 0.5]

        val = np.vstack(
            [changes(1), weights @ np.array([changes((t + 1) / 2) for t in times]) / 2]
        )
        return val * exp(-t * t / 2) / sqrt(2 * pi)

    result, error = quad_vec(integrand, -10, 10, epsrel=1e-11, epsabs=1e-13)
    assert error < 1e-11
    for j, label in enumerate(("sharp", "strict")):
        row = fixed["records"][1]["readings"][label]
        np.testing.assert_allclose(
            result[:, j],
            [row["lower_at_11"] - j / 2, -29 / 2 * row["signed_change"]],
            atol=1e-12,
            rtol=0,
        )
