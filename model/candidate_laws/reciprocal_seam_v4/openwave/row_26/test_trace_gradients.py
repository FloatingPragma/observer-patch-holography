"""Check the trace using the minimally coupled stress, independently of the improvement."""

import json
from math import sqrt

import numpy as np
import pytest
import sympy as sp

from . import trace_gradients as t


def test_four_directions_and_residual_freedom():
    g = sp.Matrix([[1, *(-n)] for n in t.DIRECTIONS])
    z = sp.Symbol("z")
    assert abs(g.det()) == 2
    assert (
        sp.expand(
            (g.T * g).charpoly(z).as_expr() - (z - 1) * (z - 2) * (z * z - 5 * z + 2)
        )
        == 0
    )
    # Any three gradients leave a nonzero symmetric ambiguity: B=b⊗b.
    for i in range(4):
        rows = g.copy()
        rows.row_del(i)
        rows = rows * sp.diag(-1, 1, 1, 1)
        u = rows.nullspace()[0]
        residual = u * u.T
        assert (rows * residual).is_zero_matrix and not residual.is_zero_matrix


def test_profiles_and_full_derivative():
    h = t.h
    ref = json.loads(h.OUT.read_bytes())
    k = np.array(ref["gain_coefficients"])
    star = k @ h.CENTRE
    contact = 2 * h.t.guide.ordered(h.t.guide.tapes(4)).imag
    for axis in t.DIRECTIONS:
        a = np.r_[1, axis]
        b = np.r_[1, -axis]
        read = t.pulse(axis, 160, contact)
        for delta in (
            np.array([[0, 0, 0, 0], [1, -1, 0, 0], [1, 2, -1, 1], [-2, -1, 1, 1]]) / 32
        ):
            target = (a @ delta + t.SIGNS * (b @ delta) ** 2) / 2
            np.testing.assert_allclose(read(h.CENTRE + delta), target, atol=1e-13)
        conf, extra = t.gradients(star, read)
        # In the minimal mass²=2 action the derivative of the mass term
        # vanishes here. Only d[∂Φ ⊗ ∂Φ − η (∂Φ)² / 2] survives.
        kin = np.outer(a, b) + np.outer(b, a)
        pressure = kin - h.ETA * np.trace(h.ETA @ kin) / 2
        minimal = star**2 * b[:, None, None] * pressure
        np.testing.assert_allclose(conf - extra / 6, minimal, atol=1e-12)
        np.testing.assert_allclose(
            star**2 * np.einsum("iab,ab->i", minimal, h.ETA),
            4 * star**4 * b,
            atol=1e-13,
        )

        def reverse(x):
            return read(x)[::-1]

        np.testing.assert_allclose(
            t.gradients(star, reverse), -np.stack([conf, extra]), atol=1e-12
        )


def test_calibration_and_two_failure_controls():
    r = t.report()
    saved = json.loads(t.OUT.read_bytes())
    for name in (
        "manifest_sha256",
        "group",
        "calibration_sha256",
        "directions",
        "measured_lambda",
        "measured_metric_response",
    ):
        assert saved[name] == r[name]
    star = r["A_star"]
    assert star == pytest.approx(saved["A_star"], abs=1e-14)
    target = -24 * star**4 * np.column_stack([np.ones(4), -t.DIRECTIONS])
    for key, receipt in r["grids"].items():
        for name, x in receipt.items():
            np.testing.assert_allclose(
                x, saved["grids"][key][name], rtol=1e-12, atol=1e-13
            )
        np.testing.assert_allclose(
            receipt["trace_gradient_per_lambda"], target, atol=1e-12
        )
        assert receipt["minimal_mass2_smallest_singular"] == pytest.approx(
            4 * star**4 * sqrt((5 - sqrt(17)) / 2), rel=1e-12
        )
        for name in (
            "central_stress_max",
            "divergence_max",
            "trace_gradient_lambda_zero_max",
        ):
            assert receipt[name] < 1e-12
    for name, x in r["frozen"].items():
        np.testing.assert_allclose(x, 0, atol=1e-13)
        np.testing.assert_allclose(x, saved["frozen"][name], atol=1e-13)
