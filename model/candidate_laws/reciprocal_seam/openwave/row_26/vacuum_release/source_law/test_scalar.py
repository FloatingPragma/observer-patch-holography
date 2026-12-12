"""Static-mode control, smooth diagonal derivatives and finite comparisons."""

import json
import numpy as np
from scipy.special import roots_legendre

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.source_law import (
    scalar as s,
)


def test_circulation_filter():
    lam = np.array([0, 0.01, 0.02, 1, 3, 9])
    theta = np.arccos(1 - lam / 18)
    steps = np.arange(2 * s.pulse.ORDERS + 1)[:, None]
    # Unit circulation drives the raw face with -h λ sin(nθ)/sin θ.
    B = -np.sqrt(lam / (1 - lam / 36)) * np.sin(steps * theta)
    value = s.coordinate(np.rint(B * s.MAGNETIC))
    assert value[0] == 0
    target = 1 / np.sqrt(lam[1:] * (1 - lam[1:] / 36))
    assert max(abs(value[1:] - target)) < s.error()["face"]


def test_smooth_cone_diagonal_without_image_derivative_formula():
    # Differentiate a full two-angle kernel by symmetric differences.
    step = 0.001
    x = np.array([[0, 0], [step, 0], [-step, 0], [0, step], [0, -step]]) + [0, 1]
    r = np.linalg.norm(x, axis=1)
    phi = np.arctan2(x[:, 1], x[:, 0])
    nodes, w = roots_legendre(200)
    for p in (6 / 5, 6 / 4):
        angles = p * (np.pi + phi[:, None] - phi[None, :])
        H = np.zeros((5, 5))
        for t, weight in zip((nodes + 1) * 32, w * 32, strict=True):
            a = -p * np.sin(angles) / (2 * np.pi * (np.cosh(p * t) - np.cos(angles)))
            hyp = np.sqrt(r[:, None] ** 2 + r**2 + 2 * r[:, None] * r * np.cosh(t))
            H -= weight * (a + a.T) * hyp
        lap = (H[0, 1:].sum() - 4 * H[0, 0]) / step**2
        cross = sum(H[i, i] - 2 * H[i, j] + H[j, j] for i, j in ((1, 2), (3, 4))) / (
            4 * step**2
        )
        assert abs(-18 * lap - 12 * cross - s.factor(p)) < 5e-5


def test_signed_secant_and_static_cancellation():
    t = np.array([[0, 0], [1, 1], [2, 4], [3, 9]], float)
    a = s.prediction(t)
    b = s.prediction(t + [3, -9])
    np.testing.assert_allclose(a["per_inverse_radius"], b["per_inverse_radius"])
    h = s.HEIGHT * np.array(s.DEPTHS)
    slopes = s.prediction(np.column_stack((s.G / (12 * h), np.zeros(4))))
    np.testing.assert_allclose(slopes["per_inverse_radius"], [1, 1])


def test_reported_deviation():
    book = json.loads((s.HERE / "scalar.json").read_text())
    chart = book["sphere"]
    q = np.array(chart["per_inverse_radius"])
    assert np.all(np.array(chart["by_channel"]) > 0)
    for tag, values in chart["scaled_material_over_flat_coefficient"].items():
        frac = q / values - 1
        assert np.min(frac) > 0.03 and np.max(frac) < 0.036
        assert np.all(q - values > 100 * np.array(s.error()["per_inverse_radius"]))
        assert np.all(
            np.array(chart["predicted_inward"][tag]) > chart["material_inward"][tag]
        )
    four, five = [book["wedges"][k] for k in ("4", "5")]
    ratio = four["per_inverse_radius"][1] / five["per_inverse_radius"][1]
    assert book["energy_ratio"] < 2 < 2.8 < ratio < 2.9
