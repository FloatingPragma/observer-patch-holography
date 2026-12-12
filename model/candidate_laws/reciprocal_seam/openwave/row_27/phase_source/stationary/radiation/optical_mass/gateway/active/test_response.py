"""Both exits, flux work, the causal interval and the second receiver."""

import json
import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
pytestmark = pytest.mark.collider


from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active import (  # noqa: E402
    response as a,
)


def test_arbitrary_angles_and_controls():
    rng = np.random.default_rng(20261213)
    alpha, delta = rng.normal(size=(2, 91))
    for h in (0.0, 0.09, a.H, -a.H, 0.7):
        z = a.active(delta, alpha, h)
        np.testing.assert_allclose(
            z, np.sin(h) * (1 - np.cos(delta)), rtol=0.0, atol=1e-15
        )
        np.testing.assert_allclose(a.active(-delta, alpha, h), z, rtol=0.0, atol=1e-15)
    for angle in (-0.76, 0.0, 2.71):
        record = a.work(angle)
        for key, s in (("blue", 1), ("red", -1)):
            np.testing.assert_allclose(
                record[key]["current"],
                a.W / 2 * np.cos(a.H) * np.sin(angle),
                atol=1e-14,
            )
            np.testing.assert_allclose(
                record[key]["squared"], a.W**2 / 2 * (1 + s * np.sin(a.H)), atol=1e-14
            )


def test_actual_electric_outputs():
    # A finite Fourier polynomial with nonzero incident current. The chosen
    # bandwidth leaves room for +/- W on either side without aliasing.
    n = 43
    k = np.rint(n * np.fft.fftfreq(n))
    rng = np.random.default_rng(783)
    psi = rng.normal(size=n) + 1j * rng.normal(size=n)
    psi[np.abs(k) > 8] = 0
    psi /= np.linalg.norm(psi)
    field = np.fft.ifft(psi, norm="ortho")
    angle = 2 * np.pi * a.W * np.arange(n) / n

    def after(sign):
        y, _ = a.gate.exits(angle, sign)
        coefficients = np.fft.fft(field[:, None] * y, axis=0, norm="ortho")
        return np.sum(abs(coefficients) ** 2, axis=1)

    change = after(-1) - after(1)
    p = abs(psi) ** 2
    pred = np.sin(a.H) * (p - 0.5 * (np.roll(p, a.W) + np.roll(p, -a.W)))
    np.testing.assert_allclose(change, pred, rtol=0.0, atol=2e-16)
    assert abs(k @ change) < 1e-14
    for bias in (-6.0, 0.0, 4.5):
        measured = 6 * a.H * ((k + bias) ** 2 @ change) / (2 * a.K)
        np.testing.assert_allclose(
            measured, a.work(0.6)["work_delta"], atol=1e-14, rtol=0.0
        )


def test_free_history_and_second_exit():
    # Independent c2 Fourier modes. No periodic image reaches the detector.
    positions = np.array([[0, 0], [1, 0], [16, 0], [48, 0], [64, 0]])
    trajectory = a.green(positions)
    n = 448
    assert n - 64 > a.LAGS
    p = np.pi * np.arange(n) / n
    u, v = p[:, None], p[None, :]
    lam = 4 * (np.sin(u) ** 2 + np.sin(v) ** 2 + np.sin(u - v) ** 2)
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    for lag in (1, 16, 64, 192, 352):
        ratio = np.sin(lag * theta) / np.where(theta == 0, 1.0, np.sin(theta))
        propagator = np.fft.ifft2(-a.H * lam * ratio).real
        np.testing.assert_allclose(
            trajectory[lag], propagator[tuple(positions.T)], atol=1e-14, rtol=0.0
        )
    for i, (x, _) in enumerate(positions):
        assert np.all(trajectory[:x, i] == 0)
    v = a.passive.vs(positions)
    sample = trajectory[[1, 34, 82, 200, 256, 352]]
    predicted = a.differences(sample, v)
    direct = a.signed_hits(sample, v)
    assert predicted.imag.min() >= -1e-15
    assert predicted.imag.max() > 0.01
    np.testing.assert_allclose(predicted, direct, atol=1e-15, rtol=0.0)


def test_uniform_draw_and_late_reversal():
    rec = json.loads((a.HERE / "readings.json").read_text())
    assert rec["slots"] == 383328 == a.LAGS * len(a.gate.packet()[0]) * a.CHOICES**2
    for label in ("blank", "standing"):
        flips = []
        for row in rec["readings"][label]:
            assert row["quadrature_changes"][0] == 0
            assert min(row["quadrature_changes"][1:]) > 0
            assert row["per_draw_x"] > 0
            np.testing.assert_allclose(
                row["per_draw_x"] * rec["slots"], row["sum_x"], atol=1e-16
            )
            np.testing.assert_allclose(
                row["predicted_x"], row["per_draw_x"], rtol=0.0, atol=5e-20
            )
            if row["early_x"] * row["late_x"] < 0:
                flips.append(row["radius"])
        assert flips == [24, 28, 32]


def test_native_pulse_kernel():
    from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway import (
        native,
    )

    # The direct seam phase and common colour phase drop out even with distinct
    # link coordinates in the two entries of the reduced field kernel.
    for x, y in ((-0.34, 1.9), (1.2, 0.13), (0.6, 0.6)):
        b, r = native.columns(x, 0.45, a.H)
        second_b, second_r = native.columns(y, -0.27, a.H)
        observed = np.vdot(r, second_r) - np.vdot(b, second_b)
        np.testing.assert_allclose(observed, a.active(y - x, x), atol=1e-14, rtol=0.0)
