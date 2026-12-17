"""Controls for the conditional tensor calculation, including real perturbations."""

from math import sqrt

import numpy as np

from . import cross as c


def test_all_components():
    report = c.run()
    assert report["cases"] == 36
    for name, err in report["max_abs_error"].items():
        assert err < {"background": 2e-7, "normal": 1e-8, "components": 1e-8}.get(
            name, 1e-12
        )


def perturb(y, p, alpha, eps):
    # Two new coordinate increments and a finite real perturbation.
    def field(z):
        return c.metric(z, p, alpha, eps)

    return (4 * c.einstein(field, y, 0.0025) - c.einstein(field, y, 0.005)) / 3


def test_real_perturbations_and_trace():
    # Include one point with s>1, beyond the region of through-origin surveys.
    for y in (np.array([0.05, -0.25, 0.35, 0.2]), np.array([0.45, 0.2, -0.1, 0.05])):
        s, _, g = c.graph(y)
        for alpha, u in ((0.0, c.RAY), (1.0, c.RAY), (1 / (3 * c.pi), c.MIX)):
            p = np.r_[1.0, u]
            _, deriv = c.linearized(y, p, alpha)

            eps = 0.002
            sampled = (perturb(y, p, alpha, eps) - perturb(y, p, alpha, -eps)) / (
                2 * eps
            )
            np.testing.assert_allclose(sampled, deriv, rtol=0, atol=3e-6)
            expected = 4 * alpha / 7 * s * (21 * (p @ y) ** 2 - 3 * p @ c.ETA @ p)
            assert abs(np.trace(np.linalg.solve(g, deriv)) - expected) < 1e-8


def test_falsifying_double_cross_term():
    # At nominal alpha zero, dropping the 1/2 in the symmetric product
    # doubles the cross coefficient, corresponding to actual alpha = -1.
    y, p, n, _ = c.event((-0.75, 0.0, 0.0), c.SHARED, c.RAY)
    _, zero = c.linearized(y, p, 0.0)
    _, wrong = c.linearized(y, p, -1.0)
    assert abs(n @ zero @ n) < 1e-8
    assert abs(n @ wrong @ n - 0.32 * 4 / (7 * sqrt(2))) < 1e-8


def test_discriminating_paths_if_identified():
    for a in c.ALPHAS:
        # This first difference is in k(U,U). The proper clock-rate
        # difference at fixed tangents has the opposite sign.
        assert abs(c.radial_control(a) + 3 * (1 - a) / (14 * sqrt(2))) < 1e-13
        assert (
            abs(c.timer_control(a) + (1 - a) * (1 / (70 * sqrt(2)) + 1 / 168)) < 1e-13
        )
