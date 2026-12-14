"""Pitch intervals suffice even if the envelope is displaced."""

import json

import numpy as np
import pytest

from . import rim_action as rim
from .history_check import compare


def test_interval_inversion():
    raw = rim.read()
    stored = json.loads(rim.OUT.read_bytes())
    # The inverse amplifies the rounding of the paired hit probabilities.
    for key in ("inverse", "error_gains"):
        np.testing.assert_allclose(
            raw["volume"].pop(key), stored["volume"].pop(key), atol=2e-6, rtol=0
        )
    compare(raw, stored)
    k = np.array(raw["pitches"])
    for key, z in [("fixed_volume", 0.004), ("same_with_offset", -0.009)]:
        rows = raw["synthetic"][key]
        for label, offset in [("envelope", 0), ("carrier", np.pi)]:
            s = rows[label]
            assert abs(s["origin"] - offset) < 1e-10
            assert abs(s["shape"] - 0.12) < 1e-10
            assert abs(s["lapse"] - 0.02) < 1e-10
            assert abs(s["offset_term"] - z) < 1e-10
            assert abs(s["volume"]) < 1e-10
        np.testing.assert_allclose(
            rows["carrier"]["pooled"], rows["envelope"]["pooled"], atol=1e-13
        )
    uniform = raw["synthetic"]["flat_moving_rim"]["envelope"]
    with pytest.raises(ValueError):
        rim.decode(k, uniform["angular"], uniform["pooled"])


def test_direct_volume():
    raw = json.loads(rim.OUT.read_bytes())["volume"]
    k = np.asarray(raw["knots"])
    assert abs(k[0] - np.pi / 4) < 1e-10
    # Compare against the full-precision symbol before propagating through
    # the measured inverse. Its product residual bounds the change on each axis.
    w = np.arccos((1 + np.cos(k)) / 2)
    v = np.sin(k) / (2 * np.sin(w))
    ideal = np.column_stack(
        (np.ones(3), -3 * np.diff(w / v) / np.diff(k), -3 * np.diff(1 / v) / np.diff(k))
    )
    assert np.linalg.norm(raw["inverse"] @ ideal - np.eye(3), np.inf) < 2e-8
    # Independent check at shifted momentum origins, allowing arbitrary z.
    x, q = np.polynomial.legendre.leggauss(16)
    nodes = k[:-1, None] + np.diff(k)[:, None] * (x + 1) / 2
    for params in np.eye(4):
        for alpha in (0, 0.8, np.pi):
            j, t = rim.forward(nodes, alpha, params)
            means = (3 * t - 2 * j) @ q / 2
            shape, radius, lapse, z = params
            np.testing.assert_allclose(
                raw["inverse"] @ means,
                [shape + 3 * radius, lapse, z],
                rtol=0,
                atol=2.1e-8,
            )


def test_volume_precision():
    data = json.loads(rim.OUT.read_bytes())["volume"]
    k = np.asarray(data["knots"])
    w = np.asarray(data["frequencies"])
    v = np.mean(data["currents"], axis=1)
    inv = np.asarray(data["inverse"])
    ek, ew, ev = 0.0000014, 0.0000031, 0.000021
    a = np.linalg.inv(inv)
    e1 = (ev * w + ew * v) / (v * (v - ev))
    e2 = ev / (v * (v - ev))
    err = np.column_stack((np.zeros(3), e1[:-1] + e1[1:], e2[:-1] + e2[1:]))
    err = (3 * err + 2 * ek * abs(a)) / (np.diff(k)[:, None] - 2 * ek)
    err[:, 0] = 0  # the coefficient of the volume term is identically one
    assert np.linalg.norm(abs(inv) @ err, np.inf) < 0.097
    assert np.linalg.norm(inv, np.inf) < 58.32
