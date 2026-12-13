"""Cross-check the two-arm bound using numerical modes and an exact free graph."""

import json
from fractions import Fraction
from math import pi
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm

from ...runner import check
from ..joint_field.vacuum import G, modes
from . import common


def test_record():
    fixed = json.loads(Path(common.__file__).with_suffix(".json").read_bytes())
    check(common.read(), fixed)
    assert Fraction(fixed["checks"]["two_arm_lower"]) > Fraction(217, 1000000)
    assert fixed["checks"]["tip_probability_floor"] > 0.08


def test_continuous_kernel():
    c, tips, curl, areas, k, v, lift, _, e = modes()
    axes = (curl / np.sqrt(areas) @ v) / np.sqrt(k)
    theta = np.arccos(1 - k / 18)
    assert max(k / 9) < 1 and max(theta / np.sin(theta)) < 1.25
    assert max(np.sum(abs(lift.T @ axes) ** 2, axis=0)) < 32
    assert e @ e == 11
    rows = [c.index[i] for i in common.READERS]
    assert [c.seams[i] for i in tips[:2]] == list(common.TIPS)
    r = np.sqrt(k) / 3
    a = np.array([[1, 0], [0, 1]])
    # Exponentiate the two-dimensional fractional logs directly.
    for s in np.arange(1, 50) / 50:
        f = np.array(
            [
                expm((m - np.cos(t) * a) * s * t / np.sin(t))[0, 0]
                for z, t in zip(r, theta, strict=True)
                for m in (np.array([[1 - z * z, z], [-z, 1]]),)
            ]
        )
        response = (axes[rows] * (f - 1)) @ axes[tips[:2]].T
        norm = s * (1 + s) * (1 - s) * (2 + s) / 24
        assert np.min(response.sum(axis=1)) > 0.0148 * norm
        assert np.max(abs(response).sum(axis=1)) < 0.0223 * norm
        assert max(abs(response[0, 1]), abs(response[1, 0])) < 0.0008 * norm


def test_reference_and_current():
    lap = 2 * sp.eye(3)
    for i in (1, 2):
        op = sp.eye(3)
        op.row_swap(0, i)
        lap -= op
    psi = sp.eye(3)[:, 0]
    assert lap**2 * psi == 3 * lap * psi
    assert lap * psi == sp.Matrix([2, -1, -1])
    for i in (1, 2):
        p = sp.diag(*[int(j == i) for j in range(3)])
        assert set((sp.I * (lap * p - p * lap)).eigenvals()) == {-1, 0, 1}
    assert G == pi / 4
    for t in np.arange(1, 101) / 100:
        wave = expm(-1j * t * G * np.array(lap, float))[:, 0]
        np.testing.assert_allclose(
            abs(wave[1:]), 2 * np.sin(3 * G * t / 2) / 3, atol=2e-15, rtol=0
        )
        assert abs(wave[1]) <= G * t
