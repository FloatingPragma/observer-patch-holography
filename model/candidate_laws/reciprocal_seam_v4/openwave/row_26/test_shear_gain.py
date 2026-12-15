"""Time, polarization, census and denominator controls."""

from math import pi, sqrt
import json

import numpy as np
import pytest

from . import shear_gain as s


def test_fourth_moments_and_independent_projector():
    n = s.vertices()
    eye = np.eye(3)
    np.testing.assert_allclose(n.T @ n / 12, eye / 3, atol=1e-15)
    x = np.einsum("ij,kl->ijkl", eye, eye)
    np.testing.assert_allclose(
        np.einsum("ni,nj,nk,nl->ijkl", n, n, n, n) / 12,
        (x + x.swapaxes(1, 2) + x.swapaxes(1, 3)) / 15,
        atol=1e-15,
    )
    for u in n:
        p = eye - np.outer(u, u)
        a = s.polarizations(u)
        proj = (
            np.einsum("ik,jl->ijkl", p, p)
            + np.einsum("il,jk->ijkl", p, p)
            - np.einsum("ij,kl->ijkl", p, p)
        ) / 2
        np.testing.assert_allclose(np.einsum("aij,akl->ijkl", a, a), proj, atol=1e-15)
    np.testing.assert_allclose(s.overlap(n, s.basis()), 0.4 * np.eye(5), atol=1e-15)
    assert np.ptp(np.linalg.eigvalsh(s.overlap(np.eye(3), s.basis()))) > 0.16


def test_one_step_and_time_orientation():
    n = 64
    a, b = np.array([s.weights(i / n) for i in range(n + 1)]).T
    t = s.guide.tapes(n)
    lag = np.arange(n + 1)[:, None] - np.arange(n + 1)

    def bracket(y):
        im = s.guide.ordered(y).imag
        return a @ (np.sign(lag) * im[np.abs(lag)]) @ b / (2 * pi)

    q = s.incoming(n)
    assert bracket(t) == pytest.approx(q["commutator"])
    assert q["one_step_only"] == pytest.approx(q["commutator"])
    t[..., 1] = 1 - t[..., 1]
    assert bracket(t) == pytest.approx(-q["commutator"])
    assert s.incoming(n, 0)["commutator"] == 0


def test_gain_degeneracy_and_finite_reference():
    r = s.report()
    q = json.loads(s.OUT.read_bytes())
    assert r["physical_shear_ratio"] is None and r["inferred_Newton_constant"] is None
    for k in ("contractions", "traceless_eigenvalues", "axis_control", "continuum"):
        np.testing.assert_allclose(r[k], q[k], atol=1e-14)
    np.testing.assert_allclose(
        r["contractions"], np.cos(2 * np.deg2rad(r["arm_degrees"])) / 5, atol=1e-15
    )
    errors = []
    for u, v in zip(r["scalar_windows"], q["scalar_windows"], strict=True):
        assert u == pytest.approx(v)
        errors.append(abs(u["commutator"] / r["continuum"] - 1))
    assert max(np.diff(errors)) < 0 and errors[-1] < 0.0031
    p = float(s.census.PIXEL)
    a = r["nominal_202"]
    for k, v in a.items():
        assert v == pytest.approx(q["nominal_202"][k], abs=0, rel=1e-10)
    assert a["guide_fraction"] == pytest.approx(p / 32)
    assert a["required_ratio"] * s.census.CELLS * p / 4 == pytest.approx(32 * pi**2 / 5)
    for cells in (12, s.census.CELLS):
        c = s.calibration(cells, p / 4, sqrt(32 / p))
        assert c["guide_fraction"] == pytest.approx(1)
        assert s.calibration(cells, p / 4, 2.0)["guide_fraction"] == pytest.approx(
            4 * p / 32
        )
