"""Independent six-holder launch and detector checks for the calibration."""

import json
from math import asin, pi, sqrt
import numpy as np

from ..row_26.history_check import compare
from ..row_26 import six_radii as s
from . import dispersion_survey as probe


def test_receipt_and_flips():
    data = json.loads(probe.OUT.read_bytes())
    compare(probe.read(), data)
    assert data["chart"] == s.chart()
    assert abs(data["transfer"] - 0.5) < 1e-13
    for n, r in enumerate(data["records"]):
        for direction, sign in [("positive", 1), ("negative", -1)]:
            for raw in r[direction].values():
                k, w = probe.invert(raw)
                assert abs(k - sign * probe.PITCH[n]) < 1e-10
                assert abs(np.cos(w) - (1 + np.cos(k)) / 2) < 1e-10
    # Removing coherences before A destroys both spatial quadratures.
    xy = probe.quadratures(data["marked"])
    assert np.linalg.norm(xy) < 1e-10


def test_detector_on_mixed_source():
    # Build the complete altered block at release. Test full probabilities,
    # including the 1/9 background, on a sensitive Y setting.
    raw = json.loads(probe.OUT.read_bytes())["records"][0]["positive"]
    x = np.array([-np.exp(-1j * pi / 3), 1, -np.exp(1j * pi / 3)])
    beam = np.kron(x, [1, 1j]) / sqrt(6)
    image = s.A.conj().T @ beam
    change = np.outer(image, image.conj()) - np.eye(6) / 6
    v = (s.EYE[2] + 1j * s.EYE[3]) / sqrt(2)
    assert 1 / 729 - probe.T / 6 - probe.H * 5 / 6 > 0
    for name, d in s.launches():
        for i, sign in enumerate((-1, 1)):
            block = s.EYE / 729 + probe.T * (d - s.EYE / 6) + sign * probe.H * change
            assert np.linalg.eigvalsh(block).min() > 0
            for gate in [s.A, s.B, s.A]:
                block = gate @ block @ gate.conj().T
            # The other 80 choices for the four spectator colours stay uniform.
            hit = 80 / 729 + np.vdot(v, block @ v).real
            assert abs(hit - raw[name]["back"][2][i]) < 1e-13
    # The even and odd variations really change the raw local measurement.
    assert abs(raw["inner"]["back"][1][0] - raw["even_inner"]["back"][1][0]) > 0.0025


def test_resolution():
    eps = 1e-10
    dk = asin(3 * sqrt(2) * eps / probe.H)
    assert dk < 0.000014
    for k in probe.PITCH:
        band = probe.stencil(k, 0.5)
        w = band["omega"]
        exits = np.arccos(
            np.sqrt(np.cos(w) ** 2 + np.array([-1, 1]) * 4.5 * eps / probe.H)
        )
        assert np.max(abs(exits - w)) < 0.000031
        # For these intervals cot k and cot w decrease. Enclose sin k
        # using the Lipschitz bound, and multiply signed factors at corners.
        low, high = k - dk, k + dk
        wl = probe.stencil(low, 0.5 - eps)["omega"]
        wh = probe.stencil(high, 0.5 + eps)["omega"]
        assert 0 < wl < wh < pi / 2
        vl = (0.5 - eps) * (np.sin(k) - dk) / np.sin(wh)
        vh = (0.5 + eps) * (np.sin(k) + dk) / np.sin(wl)
        for slope in (
            1 / np.tan(high) - vh / np.tan(wl),
            1 / np.tan(low) - vl / np.tan(wh),
        ):
            for end in (low, high):
                assert abs(slope * end - band["elasticity"]) < 0.0002
