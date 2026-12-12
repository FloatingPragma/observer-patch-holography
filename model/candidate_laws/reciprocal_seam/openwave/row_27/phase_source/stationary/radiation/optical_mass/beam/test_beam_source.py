"""Test the source layer and the limiting transfer independently."""

import json
import numpy as np
import pytest

pytest.importorskip(
    "science.standing_beam.beam",
    reason="Use PYTHONPATH set to the Large Defect Collider checkout.",
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.beam import (
    compare as c,
)  # noqa: E402

pytestmark = pytest.mark.collider


def test_stationary_radii_and_columns():
    t = c.t
    np.testing.assert_allclose(
        c.angular(np.arange(6) * np.pi / 3), t.m.coefficient(), rtol=5e-14
    )
    # The endpoints control the exact impact derivative, also for a noncircular contour.
    d = 1e-5
    np.testing.assert_allclose(
        (c.column(0.5 + d) - c.column(0.5 - d)) / (2 * d), -2 * np.sqrt(3), rtol=4e-10
    )
    for key, z in c.limit(nodes=24).items():
        np.testing.assert_allclose(z, c.limit(nodes=32)[key], rtol=2e-12)


def test_finite_columns_and_directions():
    report = json.loads(c.OUT.read_text())
    for w in [2, 4]:
        row = report[str(w)]
        for along, trial in zip(row["along"], row["runs"], strict=True):
            assert 0.998 < along["minimum"] < along["maximum"] < 1
            r = trial["r"]
            assert len(along["values"]) == 1 + r
            assert trial["slots"] == (1 + report["horizon"]) * sum(
                2 * r - 1 + (j % 2) for j in range(-r + (w == 2), r + 1 - (w == 2))
            )
            for rec in [*trial["rows"], trial["narrow"], trial["wide"]]:
                assert rec["delay"] > 0 and rec["lag"] > 0 and rec["angle"] < 0
            np.testing.assert_allclose(
                along["values"], along["values"][::-1], atol=2e-15
            )
    assert (
        abs(report["centre_block"]["rows"][-1]["angle"])
        < abs(report["2"]["runs"][-1]["rows"][-1]["angle"]) / 10
    )


def test_complex_chart_transfer():
    # Direct inverse on a tall finite chart vs the exact outgoing Green function.
    from scipy.linalg import solve_banded

    for xi in (0, 0.001, 0.5, 2.4):
        for z in (0.03 + 0.12j, 0.3 + 0.1j, 0.8 + 0.04j):
            beta = 2 * np.cos(xi / 2)
            diag = 6 - 2 * np.cos(xi) - (2 - 2 * np.cos(z)) / c.t.f.H**2
            q = np.arccos(diag / (2 * beta))
            assert q.imag > 0
            assert (
                q.imag
                >= 2 * np.arcsinh(np.sinh(z.imag / 2) / (np.sqrt(2) * c.t.f.H)) - 3e-15
            )
            j = np.arange(-500, 501)
            matrix = np.tile(np.array([-beta, diag, -beta])[:, None], (1, len(j)))
            answer = solve_banded((1, 1), matrix, 1.0 * (j == 0))
            np.testing.assert_allclose(
                answer,
                1j * np.exp(1j * q * abs(j)) / (2 * beta * np.sin(q)),
                atol=4e-14,
            )


def test_resolved_narrow_band_control():
    # A different finite spectral window can identify an outward turn.
    r = 40
    half = c.SIZE // 2
    i, j = np.ogrid[-half:half, -half:half]
    chi = c.field(c.t.variance(c.SIZE))
    mask = (abs(j) < r) & (abs(2 * i + j - r) < 2 * r)
    x, y, z = c.beam.transmit(mask * chi, r, c.END)
    w = np.maximum(1 - (3 * x / r) ** 2, 0) ** 6
    dx = w * x / (w @ x**2)
    n = np.arange(113)
    kernel = (1 - (2 * n / 112 - 1) ** 2) ** 6 * np.exp(-1j * 0.38 * n)
    dy = np.gradient(np.convolve(y, kernel)[: len(y)])
    a = np.convolve(z @ dx, kernel)[: len(y)]
    angle = -c.t.f.C * np.real(dy.conj() @ a) / (abs(dy) @ abs(dy))
    np.testing.assert_allclose(angle, 5.05012551e-6, rtol=2e-7)
