"""Calibration, signatures, curvature and the massless scalar substitution."""

from itertools import product
import json
import numpy as np
import pytest
from . import affine_patch as p


def test_native_receipt():
    data = json.loads(p.OUT.read_bytes())
    trial = p.report()
    assert trial["group"] == data["group"] == 4077605815
    assert data["manifest_sha256"] == trial["manifest_sha256"]
    for name, calc in trial["fields"].items():
        src = data["fields"][name]
        for key in (
            "sharp_excess",
            "covector",
            "conditional_curvature",
            "equal_gain_curvature",
            "raw_error_interval",
            "equal_gain_error_interval",
            "conformal_term",
        ):
            np.testing.assert_allclose(calc[key], src[key], atol=2e-9, rtol=0)
        for tag, row in calc["readings"].items():
            np.testing.assert_allclose(src["readings"][tag], row, atol=2e-9, rtol=0)
            assert abs(row[0] - row[1]) < 1e-7
        for pair, row in calc["angular_forecast"].items():
            assert (
                abs(row["angular"] - src["angular_forecast"][pair]["predicted"]) < 1e-7
            )
        assert len(calc["angular_forecast"]) == 5
    assert trial["observed_scalar_field_gain"] is None


def test_clock_errors_and_controls():
    for field in json.loads(p.OUT.read_bytes())["fields"].values():
        for signs in product((-1, 1), repeat=3):
            x = np.array(field["sharp_excess"]) + p.CLOCK_ERROR * np.array(signs)
            h, d = p.patch(p.fe.price(x))
            for coeff, key in (
                (d, "raw_error_interval"),
                (d / h[0] ** 2, "equal_gain_error_interval"),
            ):
                lo, hi = field[key]
                assert lo < coeff < hi
    with pytest.raises(ValueError):
        p.patch(np.diag([1, 0]))
    with pytest.raises(ValueError):
        p.patch(np.array([[1, 3], [0, 1]]))
    with pytest.raises(ValueError):
        p.bounds(0.05, 0.4, 0.1)
    with pytest.raises(ValueError):
        p.field_pair(np.array([0.5, 0.2, 0, 0]), np.array([0.5, 0, 0, 0]), 1, 1)


def test_conformal_clock_and_volume_on_a_changed_basis():
    price = p.fe.price(np.array([0.302183, 0.313012, 0.049804]))
    x = np.array([[0.4, 0.03j], [-0.03j, 0.25]])
    y = np.array([[0.23, 0.05j], [-0.05j, 0.11]])
    t = np.array([[1, 0.2], [0.2j, 0.8j]])  # include a common gain and shear
    u = np.linalg.inv(t)

    def interval(a, b, h):
        cov, d = p.patch(h)
        z, w = map(p.r.coordinates, (a, b))
        return p.square(z - w) / (cov @ z) / (cov @ w), d

    a, c = interval(x, y, price)
    b, d = interval(t @ x @ t.conj().T, t @ y @ t.conj().T, u.conj().T @ price @ u)
    assert abs(a * c - b * d) < 1e-12
    assert abs(a - b) > 0.01 and abs(d - c) > 0.001


def test_connection_independently():
    # Levi-Civita connection of η/A² differentiated numerically.
    for f in json.loads(p.OUT.read_bytes())["fields"].values():
        cov = np.array(f["covector"])
        eta = p.ETA

        def connection(x):
            return (
                np.einsum("jk,i->ijk", eta, eta @ cov)
                - np.einsum("ij,k->ijk", np.eye(4), cov)
                - np.einsum("ik,j->ijk", np.eye(4), cov)
            ) / (cov @ x)

        x = np.array([0.6, 0.1, -0.2, 0.04])
        step = 1e-5
        dg = np.stack(
            [
                (connection(x + d * step) - connection(x - d * step)) / (2 * step)
                for d in np.eye(4)
            ]
        )
        g = connection(x)
        ric = (
            np.einsum("kkij->ij", dg)
            - np.einsum("jkik->ij", dg)
            + np.einsum("kkl,lij->ij", g, g)
            - np.einsum("kjl,lik->ij", g, g)
        )
        np.testing.assert_allclose(
            ric,
            3 * f["conditional_curvature"] * eta / (cov @ x) ** 2,
            rtol=0,
            atol=2e-8,
        )
        ray = np.array([1, 0.6, 0, 0.8])
        assert abs(ray @ ric @ ray) < 1e-8
