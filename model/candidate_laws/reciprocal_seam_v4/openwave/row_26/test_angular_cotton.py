"""Compare to five-point differentiation in the original Cartesian pilot chart."""

import json
from pathlib import Path

import numpy as np

from . import angular_ranges as survey, spot_metric


def geometry(x, factor):
    y, tangent = survey.point(x, factor)
    g = tangent @ tangent.T
    inv = np.linalg.inv(g)
    # Remove the radial and tangential components of the quadratic coefficient.
    w = factor[-1]
    normal = w - (w @ y) * y - w @ tangent.T @ inv @ tangent
    alpha2 = (
        4 * (normal @ normal) / np.linalg.norm(spot_metric.feature(x) @ factor) ** 2
    )
    ric = 2 * g + alpha2 * (np.trace(inv) * np.eye(3) - inv)
    return np.array([g, ric - np.trace(inv @ ric) * g / 4])


def cotton(factor, h):
    x = spot_metric.CENTRE
    g, p = geometry(x, factor)
    inv = np.linalg.inv(g)
    stencil = [
        [geometry(x + k * h * e, factor) for k in (-2, -1, 1, 2)] for e in np.eye(3)
    ]
    dg, dp = np.einsum("a,iafkl->fikl", [1, -8, 8, -1], stencil) / (12 * h)
    gamma = (
        np.einsum(
            "kl,ijl->kij", inv, dg + dg.transpose(1, 0, 2) - dg.transpose(1, 2, 0)
        )
        / 2
    )
    cov = dp - np.einsum("mij,mk->ijk", gamma, p) - np.einsum("mik,jm->ijk", gamma, p)
    c = cov - cov.transpose(1, 0, 2)
    return np.sqrt(np.einsum("ijk,abc,ia,jb,kc", c, c, inv, inv, inv))


def test_covariant_differences():
    target = json.loads(Path(__file__).with_name("angular_cotton.json").read_bytes())[
        "cotton_norm"
    ]
    for h in (0.00025, 0.0001):
        result = [cotton(survey.calibration(p), h) for p in (1 / 6, 1 / 3, 1 / 2)]
        np.testing.assert_allclose(result, target, rtol=0, atol=2e-7)
        # (1-|x|², 2x, 0) normalizes to a round three-sphere.
        sphere = np.diag([1.0, 2.0, 2.0, 2.0, 0.0])
        sphere[-1, 0] = -1
        assert cotton(sphere, h) < 2e-7
