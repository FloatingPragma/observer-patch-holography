"""Finite fringe inversion, alternative arms and hidden calibration controls."""

import json
import numpy as np
import pytest
from scipy.optimize import brentq
from . import phase_volume as p


def nested_check(actual, frozen):
    if isinstance(actual, dict):
        assert actual.keys() == frozen.keys()
        for key, x in actual.items():
            nested_check(x, frozen[key])
    elif isinstance(actual, list) and isinstance(actual[0], dict):
        assert len(actual) == len(frozen)
        for x, y in zip(actual, frozen):
            nested_check(x, y)
    elif actual is None or isinstance(actual, str):
        assert actual == frozen
    else:
        np.testing.assert_allclose(actual, frozen, rtol=0, atol=2e-11)


def test_native_local_and_synthetic():
    receipt = p.read()
    nested_check(receipt, json.loads(p.OUT.read_bytes()))
    for arm in receipt["local"].values():
        pairs = np.asarray(arm["pairs"])
        np.testing.assert_allclose(pairs[:, 0], p.PITCH, atol=1e-10, rtol=0)
        np.testing.assert_allclose(
            np.cos(pairs[:, 1]), np.cos(p.PITCH / 2) ** 2, atol=1e-10, rtol=0
        )
    for row in receipt["synthetic"].values():
        assert row["held_fringe_error"] < 1e-10
        assert row["held_radial_error"] < 1e-10
        assert max(row["max_error"]) < 1e-10
        assert abs(row["volume"] - row["expected"]) < 1e-10
    f = receipt["synthetic"]["fixed_volume"]
    assert abs(f["volume"] - 4 * np.pi / 3) < 1e-10
    assert abs(f["fixed_volume_area_fraction"] - 1.15 ** (-2 / 3)) < 1e-10
    assert max(receipt["synthetic"]["clock_only"]["raw_shape"]) < 0.87


def test_two_bands_and_hidden_energy():
    w = np.arccos(np.cos(p.PITCH / 2) ** 2)
    a = 1.02
    target = np.diff(p.PITCH[:4])

    # Preserve two arbitrary angular phase differences by moving the rim
    # frequency ratio and solving anew for shift and radius.
    def miss(s):
        h = p.interval(w[:4], a, s)
        return h[1] * target[0] - h[0] * target[1]

    s = brentq(miss, -0.24, 0.04)
    h = p.interval(w[:4], a, s)
    r = target[0] / h[0]
    np.testing.assert_allclose((r * h)[:2], target[:2], atol=1e-12, rtol=0)
    assert abs(r * h[2] - target[2]) > 0.001 and abs(r - 1) > 0.005
    np.testing.assert_allclose(p.invert(w[:4], r * h), [r, a, s], rtol=0, atol=1e-12)
    # Keep the inferred shift fixed with a different rest offset and potential.
    for b in (0, 0.37):
        u = ((a - 1) * b - s) / a
        np.testing.assert_allclose(a * (w + b - u) - b, a * w + s, rtol=0, atol=1e-15)
    with pytest.raises(ValueError):
        p.invert(w[:3], target[:2])
    with pytest.raises(ValueError):
        p.pitch(np.array([np.pi / 2, 0.25]))


def test_nonuniform_clock_and_shift():
    w = np.arccos(np.cos(p.PITCH / 2) ** 2)
    for alpha in (-0.2, 0.27, np.pi):
        h = p.synthetic(w, (1.1, -0.2, -0.06, 0.011), b=0.25, alpha=alpha, n=14)
        assert abs(h["shape"] - 0.88) < 2e-11
        assert h["held_fringe_error"] < 2e-11
    # Positive control for an uncalibrated extra transverse phase
    # on the independent fifth carrier, while the first four pass.
    h = p.interval(w[:4], 0.96, 0.02) * 0.8
    r, a, s = p.invert(w[:4], h)
    held = r * np.diff(p.pitch(a * w[[1, 4]] + s))[0]
    bad = 0.8 * np.diff(p.pitch(0.96 * w[[1, 4]] + 0.02))[0] + 0.015
    assert abs(held - bad) > 0.01499


def test_same_one_band_different_volume():
    x, weight = np.polynomial.legendre.leggauss(24)
    z = (x + 1) / 2
    # A=z, dℓ=dz/q, r=z/q. All give the same centre and rim phase readings.
    for epsilon in (-0.4, 0, 0.4):
        q = np.exp(epsilon * z**2 * (1 - z * z))
        assert np.min(1 - epsilon * (2 * z**2 - 4 * z**4)) > 0
        vol = 1.5 * weight @ (z * z / q**3)
        assert abs(vol - 1) < 1e-12 if not epsilon else (1 - vol) * epsilon > 0.05
