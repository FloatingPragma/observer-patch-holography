"""Small independent checks on the actual signal and receiver comparisons."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass import (
    optics as t,
)


def test_local_ruler_and_variance():
    point = np.array([[5, -5], [0, 5], [0, 0], [4, 2], [-6, -1]])
    for h in (0, 1, -1):
        b, _ = t.m.features(point, t=8, harmonic=h)
        v = t.variance(16, h)[tuple((point + 8).T)]
        np.testing.assert_allclose(v, np.sum(b * b, axis=1), atol=1e-14)
        for w in (1, 2):
            report = t.local_ruler(v, 5, w)
            np.testing.assert_allclose(
                report["edge"], 5 * t.contrast(v, w) / (2 * t.f.H)
            )
            assert np.all(report["second"] < 0)


def test_reciprocal_signals_and_exact_sum():
    r = 7
    end = 38
    v = t.variance(64)
    traces, _ = t.propagate(v, r, end=end)
    reverse, _ = t.propagate(v, r, end=end, reverse=True)
    np.testing.assert_allclose(traces, reverse[:, :, [0, 1, 6, 5, 4, 3, 2]], atol=1e-15)
    # Rebuild by two independent torus Green functions, summing first hits.
    n = 64
    i, j = np.arange(n)[:, None], np.arange(n)[None, :]
    lam = sum(4 * np.sin(np.pi * x / n) ** 2 for x in (i, j, i - j))
    theta = 2 * np.arcsin(t.f.H * np.sqrt(lam) / 2)
    freq = np.arange(end + 1)[:, None, None] * theta
    den = np.sin(theta)
    den[0, 0] = 1
    kernels = np.fft.ifft2(-t.f.H * lam * np.sin(freq) / den).real
    incoming = np.roll(kernels, [n // 2 + r, n // 2 - r], axis=(1, 2))
    q = t.OFF + np.array([n // 2, n // 2 + r])
    np.testing.assert_allclose(traces[0], incoming[:, q[:, 0], q[:, 1]], atol=3e-15)
    current = -t.contrast(v, 2) * incoming
    for k, (a, b) in enumerate(q):
        y = np.einsum("tij,tij->", current, np.roll(kernels[::-1], [a, b], axis=(1, 2)))
        np.testing.assert_allclose(y, traces[1, -1, k], atol=1e-17)
    blocked, _ = t.propagate(0 * v, r, end=end)
    np.testing.assert_array_equal(blocked[1], 0)


def test_calibration_and_controls():
    data = json.loads(t.OUT.read_text())
    p = data["predicted_mass"]
    for r in data["radial"]:
        assert abs(r["local"]["edge"] / (2 * p) - 1) < 0.001
        assert all(x["delay"] > 0 for x in r["readings"])
        assert any(x["mass_bearing"] < 0 for x in r["readings"])
    wide = data["radial"][-1]["readings"]
    for x, y in zip(wide, data["one_turn"]["readings"], strict=True):
        assert x["delay"] > 14 * y["delay"]
    minus, plus = data["controls"]
    assert minus["readings"][-1]["bearing"] > 0 > plus["readings"][-1]["bearing"]


def test_relative_mark_separation():
    result = json.loads(t.OUT.read_text())["unequal"]
    x, y = result["first"], result["second"]
    np.testing.assert_allclose(
        y["arrival"] - x["arrival"], y["mark"] - x["mark"], atol=1e-12
    )
    np.testing.assert_allclose(x["delay"], y["delay"], atol=1e-14)
    assert x["delay"] > 0 and result["predicted_log_frequency"] < -4e-6
    assert abs(result["translated_log_frequency"]) < 1e-15
