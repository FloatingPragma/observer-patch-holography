"""Check the cone, the two path amplitudes, and an alternative optical metric."""

from fractions import Fraction as F
import json
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad

from . import read


def test_saved():
    assert read.measure() == json.loads((read.HERE / "record.json").read_bytes())


def test_first_arrivals_and_held_reflection():
    p, _ = read.prepare()
    # Construct the pulse response separately by a direct squared incidence.
    c = np.zeros((len(p["taps"]), len(p["ids"])))
    for i, (a, b) in enumerate(zip(p["left"], p["right"], strict=True)):
        c[i, a] = 1
        if b >= 0:
            c[i, b] = -1
    j = (c * (6 / np.array(p["corners"]))) @ c.T
    assert j[6, 23] == j[23, 6] == 1  # both in stored orientations
    m = np.eye(len(c)) - j / 9
    n = np.eye(len(c)) - j / 3 + j @ j / 81
    for launch in (0, -4):
        e = np.array(p["e"], float)
        e[6] += launch
        row = read.sharp(p, launch)
        assert abs(float(F(row["relay"][1])) + (m @ e)[23]) < 1e-13
        assert abs(float(F(row["sender"][2])) - (n @ e)[6] - row["reply"] / 9) < 1e-13
    # Shift the return pulse one record later. No instantaneous change at source.
    for wait in (0, 1):
        a = np.zeros(len(c))
        b = a.copy()
        for k in range(4):
            if k == wait + 1:
                b[23] -= 1
            assert (b[6] != a[6]) == (k == wait + 2)
            if k == wait + 2:
                assert abs(b[6] - a[6] - 1 / 9) < 1e-13
                break
            a, b = m @ a, m @ b


def test_two_paths():
    # Direct Gaussian integration of both material amplitudes after a pair
    # of half exchanges. Keep both outputs. Destroy coherence for the control.
    saved = read.measure()
    z, w = np.polynomial.hermite.hermgauss(48)
    split = np.array([[1, -1j], [-1j, 1]]) / sqrt(2)
    for variance in (0, 16, 32):
        means = []
        for name in ("blank", "pulse"):
            mu = float(F(saved["sharp"][name]["relay"][1]))
            e = mu + sqrt(2 * variance) * z
            paths = np.exp(-1j * np.array([e, e + 1]) ** 2 / 108) * split[:, 0, None]
            out = abs(split.conj().T @ paths) ** 2
            assert np.max(abs(out.sum(axis=0) - 1)) < 1e-14
            copied = abs(split.conj().T) ** 2 @ abs(paths) ** 2
            assert np.max(abs(copied - 0.5)) < 1e-14
            means.append((out[1] - copied[1]) @ w / sqrt(pi))
        response = (means[1] - means[0]) / 9
        assert -5.33e-6 < response < -5.29e-6
        pred = saved["coherent"]["interaction_per_visibility"][3] * np.exp(
            -variance / 5832
        )
        assert abs(response - pred) < 1e-14


def test_scale_and_nonround_control():
    a, b = sqrt(1 / 6), sqrt(7) / 6
    r = read.measure()["geometry_control"]
    for k in (0, r["nonround_tau"]):
        w = quad(lambda x: (1 + k * x * x) / x**2, a, b)[0]
        t = quad(lambda x: (1 + k * x * x) / (1 - x * x), a, b)[0]
        gamma = 1 / (2 * 137.036)
        if k == 0:
            assert abs(w * t - r["round_HL"]) < 1e-12 and gamma * w * t < 1 / 36000
        else:
            assert abs(gamma * w * t - 1 / 36) < 1e-12
