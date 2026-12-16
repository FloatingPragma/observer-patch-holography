"""Direct neutral sums and an independent check of the two visitor paths."""

import json
from cmath import exp
from math import hypot, pi, sin

import numpy as np
import pytest

from . import fork_reference as f


def test_neutral_exchange():
    # Integer Gaussian amplitudes weighted by 1/sqrt(20), then T_2Y with /2.
    words = [tuple(w) + (0,) for w in f.guide.WORDS]
    for sign, target in ((1, 60), (-1, 12)):
        phi = {}
        for w in words:
            amp = 1 if w[1] == 0 else sign * 1j
            swap = w[:1] + w[6:] + w[2:6] + w[1:2]
            phi[w] = phi.get(w, 0) + (1 - 1j) * amp
            phi[swap] = phi.get(swap, 0) + (1 + 1j) * amp
        assert sum((a.conjugate() * a) for a in phi.values()) == 80
        assert (
            sum(
                a.conjugate() * phi.get(w[:1] + w[2:0:-1] + w[3:], 0)
                for w, a in phi.items()
            )
            == target
        )


def test_first_charge_and_paths():
    vacant, upper = f.replay(0), f.replay(4)
    np.testing.assert_allclose(vacant.sum(axis=1), 1, atol=2e-14, rtol=0)
    np.testing.assert_allclose(vacant, upper[..., ::-1], atol=2e-14, rtol=0)
    np.testing.assert_allclose(
        vacant[:3, ..., 0], vacant[:3, ..., 1], atol=2e-14, rtol=0
    )
    np.testing.assert_allclose(vacant[:3, :, 0], vacant[:3, :, 1], atol=2e-14, rtol=0)
    g, chi = pi / 4, 1 / 108
    w = hypot(g, chi / 2)
    b = 1j * exp(-1j * (g + chi / 2)) * g * sin(w) / w
    a2 = 1 - abs(b) ** 2
    d = b**2 * exp(-2j * chi)
    overlap = (1 + 1j) / 2 + (1 - 1j) * np.array([0.75, 0.15]) / 2
    marked = a2**2 * (1 + abs(d) ** 2)
    clean = marked + 2 * a2**2 * (d * overlap).real
    np.testing.assert_allclose(vacant[-1, f.X, 0], clean, atol=2e-14, rtol=0)
    np.testing.assert_allclose(vacant[-1, f.X, 1], marked, atol=2e-14, rtol=0)
    assert clean[0] - clean[1] == pytest.approx(f.prediction(), abs=2e-14)


def test_receipt():
    actual = f.receipt()
    saved = json.loads(f.OUT.read_text())
    assert actual["X_Y"] == saved["X_Y"] == [1370899760, 1370901771]
    for key in ("predicted_vacant_difference", "failure_bound_32768_each_at_014"):
        assert actual[key] == pytest.approx(saved[key], abs=2e-14)
    assert actual["predicted_vacant_difference"] > 4 * 0.014
    assert actual["failure_bound_32768_each_at_014"] < 7e-5
    for key in ("vacant", "upper", "fair"):
        for field, values in actual["write_4_X"][key].items():
            np.testing.assert_allclose(
                values, saved["write_4_X"][key][field], atol=2e-14, rtol=0
            )
