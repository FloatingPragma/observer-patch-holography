"""Independent Fourier check of the finite-stencil variance response."""

import json
from math import comb

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.local import (
    compare as c,
)


def modes(size, m, lags, axis=0):
    k = 2 * np.pi * np.fft.fftfreq(size)
    x, y = np.meshgrid(k, k, indexing="ij")
    w = 6 - 2 * np.cos(x) - 2 * np.cos(y) - 2 * np.cos(x - y)
    theta = np.arccos(1 - w / 18)
    f = 1 - (1 - w / 9) ** m
    w[0, 0] = 1
    covariance = 1 / (36 * w * np.sqrt(w * (1 - w / 36)))
    link = 1 - np.exp(1j * x)
    blank = np.mean(abs(link) ** 2 * f**2 * covariance)
    paths = []
    u, v = c.mesh.U[axis]
    for n in lags:
        cross = np.conj(1 - np.exp(1j * (u * x + v * y))) * link * covariance * f
        paths.append(np.fft.ifft2(cross * np.exp(1j * n * theta))[:, 0])
    return blank, np.array(paths)


@pytest.mark.parametrize("depth", c.DEPTHS)
def test_magnetic_records(depth):
    data = json.loads((c.dual.HERE / "records.json").read_text())
    blank, paths = modes(12, depth, [1, 9])
    for z, row in zip(paths[:, 4], data["derived"], strict=True):
        prediction = 4 * c.Q**2 * z.real * z.imag / blank
        recorded = row["ratios"][row["steps"].index(depth)]
        assert abs(prediction - recorded) < 1e-13


@pytest.mark.parametrize("depth", c.DEPTHS)
def test_local_wave(depth):
    _, G = c.mesh.grid(160)
    radii = np.array([4, 12, 24])
    blank, (D, Y) = c.trace(G, depth, radii, 20)
    for axis in range(6):
        gain, values = modes(160, depth, range(21), axis)
        assert abs(gain - blank) < 5e-15
        np.testing.assert_allclose(
            values[:, radii],
            D[:, :, axis, 0] + 1j * Y[:, :, axis, 0],
            atol=5e-15,
            rtol=0,
        )
    assert not Y[: 24 - depth, 2].any()


def test_front_and_controls():
    # Evaluate the three poles before combining source directions.
    P = [np.pi * comb(2 * j - 2, j - 1) / 2 ** (2 * j - 1) for j in (3, 4, 5)]
    a = c.dual.DIR
    x = a[:, 0]
    dot = a @ a.T
    radial = np.outer(x, x)
    angular = (P[0] * dot**2 - 6 * P[1] * dot * radial + 9 * P[2] * radial**2).mean(
        axis=0
    )
    local = json.loads((c.HERE / "readings.json").read_text())
    long = json.loads((c.dual.HERE / "survey.json").read_text())
    for kind in ("coarse", "fine"):
        for panel in local[kind]:
            m = panel["depth"]
            expected = (
                2
                * c.Q**2
                * (m * c.mesh.K / 6) ** 2
                * angular
                / (panel["blank"] * c.mesh.C * c.R[:, None] ** 5)
            )
            for row in panel["rows"]:
                y = np.array(row["one"])
                full = np.array(
                    next(z for z in long[kind] if z["wait"] == row["wait"])["one"]
                )
                if row["wait"] == 16:
                    assert not y.any() and np.max(abs(full)) > 0
                    continue
                ratios = (y + np.roll(y, 3, axis=1)) / 2 / expected
                assert np.max(abs(ratios - 1)) < 0.0071
                assert np.max(abs(y / full)) < 1.794e-5
                np.testing.assert_allclose(
                    [ratios.min(), ratios.max()],
                    [row["min_ratio"], row["max_ratio"]],
                    rtol=1e-12,
                )
