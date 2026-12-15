"""Two-sided positivity with a cold spectator and the signed-beam slope."""

import json
from math import log, log1p, pi, sqrt

import numpy as np
import pytest

from . import thermal_curve as c


def test_signed_costs_and_high_frequency_control():
    src = json.loads(c.source.SOURCE.read_bytes())
    data = c.report()
    saved = json.loads(c.OUT.read_bytes())
    assert saved["beam_sha256"] == data["beam_sha256"]
    for a, b, ref in zip(data["arms"], src["arms"], saved["arms"], strict=True):
        assert a["slope"] == pytest.approx(b["conditional_entropy"], abs=1e-16)
        assert a["costs"] == pytest.approx(ref["costs"])
        assert a["band16_control_bound"] < 0.015
        assert a["band16_softened_fraction"] < 1e-42
        for panel, fixed in zip(a["trials"], ref["trials"], strict=True):
            assert panel == pytest.approx(fixed, rel=1e-10, abs=0)
        assert a["trials"][-1]["relative_entropy_per_step_bound"] < 2e-8
    last = data["arms"][-1]
    assert last["band16_linear_radius"] < 0.125
    assert 0.125 * last["band16_softened_fraction"] < last["band16_linear_radius"]


def test_full_gaussian_control():
    # Check covariance and exact relative entropy of the preparation lottery.
    rng = np.random.default_rng(45)
    n = np.repeat(np.array([50.0, 0.1, 1e-6, 1e-22, 1e-100]), 2)
    beta = np.log1p(1 / n)
    v = rng.normal(size=(3, len(n)))
    v *= sqrt(0.03 / np.sum(beta * v**2))
    d = np.diag([1, 1, -1])
    for t in [-0.125, -1e-6, 1e-6, 0.125]:
        curves = v * c.soften(n, t)
        raw = curves.T @ d @ curves
        b = 2 * t * raw / np.sqrt(n[:, None] * n[None, :])
        eigen = np.linalg.eigvalsh(b)
        bound = c.size_bound(0.03, t)
        assert sum(abs(eigen)) <= bound < 0.5
        assert np.all(1 + eigen > 0)
        kl = 0.5 * sum(eigen - np.log1p(eigen))
        assert 0 <= kl <= bound**2 / 2
    # Dropping the unobserved modes before softening can change finite readings.
    # Compare a mixture of hot and cold coordinates at fixed response.
    mix = np.zeros_like(n)
    mix[::2] = 1 / sqrt(5)
    errors = []
    for t in (1e-3, 1e-12, 1e-120):
        projected = (v @ mix) * c.soften(mix**2 @ n, t)
        reduced = (v * c.soften(n, t)) @ mix
        errors.append(np.linalg.norm(projected - reduced))
    assert errors[0] > errors[1] > errors[2]


def test_entropy_on_one_thermal_mode():
    n = 0.2
    power = 0.08

    def entropy(t):
        v = sqrt((n + 0.5) * (n + 0.5 + 2 * t * power * c.soften(n, t) ** 2)) - 0.5
        return (v + 1) * log1p(v) - v * log(v)

    for step in (1e-3, 1e-5):
        for t in (-step, step):
            cost = t * power * c.soften(n, t) ** 2 * log1p(1 / n)
            delta = cost - (entropy(t) - entropy(0))
            assert 0 <= delta <= c.size_bound(power * log1p(1 / n), t) ** 2 / 2


def test_common_diamond():
    arms = json.loads(c.source.SOURCE.read_bytes())["arms"]
    cfg = json.loads(c.OUT.with_name("harmonic_stress.json").read_bytes())
    for arm in arms:
        for m, *x in arm["tips"]:
            assert abs(m - 0.5) + np.linalg.norm(x) < 0.154
    alpha = cfg["gain_coefficients"][0]
    r = 0.2
    assert alpha < 1.03
    # Use the general flat integration with d=0 and slope alpha.
    costs = c.energies(
        dict(
            flat_radius=r,
            flat_speed=(1 - alpha**2) / (1 + alpha**2),
            one_mode=dict(centre_value=0),
        )
    )
    z = 0.206
    upper = (8 * pi**2 * r**4 / 15) * 1.03**2 * (1 + 2 * z * z) + (
        4 * pi**2 * r * r / 3
    ) * (z * z + (1 + z**4) / 2)
    assert sum(costs) < upper < 0.296
    assert c.size_bound(upper, 0.125) < 0.148
