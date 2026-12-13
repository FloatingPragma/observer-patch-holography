"""Check the inferred susceptibility against independent periodic probe products."""

import json
from pathlib import Path
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import spectral as study
from ...runner import check

DATA = json.loads(Path(study.__file__).with_suffix(".json").read_bytes())


def step(h, alpha, control):
    fields = np.array([[-2, -2, -2], [2, -2, -2], [2, 2, -2], [2, 2, 2]]) + alpha * h
    price = np.diag(((fields**2).sum(axis=1) - 12) / 108)
    u = np.eye(4)
    for links in [(1,), (0, 2)]:
        a = price.copy()
        for j in links:
            a[j : j + 2, j : j + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
        u = expm(-1j * a) @ u
    if control:
        v = np.diag(np.exp(-1j * alpha * np.array(DATA["control_phase"])))
        u = v.conj().T @ u @ v
    return u


def cycle(h, a, period, control):
    coeff = np.cos(2 * pi * np.arange(period) / period)
    u = np.eye(4)
    for c in coeff:
        u = step(h, a * c, control) @ u
    phases = -np.angle(np.linalg.eigvals(u))
    assert np.count_nonzero(abs(phases) < 0.1) == 1
    return phases[np.argmin(abs(phases))] / (coeff @ coeff)


def test_replay():
    check(study.read(), DATA)
    for name in ("long", "middle", "short", "outer"):
        assert DATA["cases"][name]["error_factor"] < 10


@pytest.mark.parametrize("key", list(DATA["cases"]))
def test_periods(key):
    rec = DATA["cases"][key]
    h = np.array(rec["profile"])
    for period, ratio in zip([1, 26, 6, 3], rec["response_ratio"], strict=True):

        def curvature(a):
            return (
                cycle(h, a, period, key == "twisted")
                + cycle(h, -a, period, key == "twisted")
            ) / a**2

        obs = (4 * curvature(0.002) - curvature(0.004)) / 3
        assert abs(obs / rec["direct"] - ratio) < 2e-7


def test_identical_stationary_control():
    h = np.array([1.0, 0, 1.0])
    for a in [-1, 1]:
        u, v = [step(h, a, b) for b in (False, True)]
        for n in range(1, 13):
            p, q = [abs(np.linalg.matrix_power(m, n)) ** 2 for m in [u, v]]
            np.testing.assert_allclose(p, q, rtol=0, atol=1e-13)
    held = np.array([abs(m @ np.ones(4) / 2) ** 2 for m in (u, v)])
    np.testing.assert_allclose(held, DATA["held"], rtol=0, atol=1e-13)
    assert abs(held[0, 1] - held[1, 1]) > 0.22
