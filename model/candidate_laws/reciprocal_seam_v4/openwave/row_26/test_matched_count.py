"""Independent integrals, thermal outcome probabilities and a phase-erasure control."""

from itertools import product
import json
from math import exp, expm1, pi, sinh

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_laguerre

from . import matched_count as m


def test_weighted_integrals():
    def density(x):
        return 4 * pi**2 * x * (1 + x * x) / (3 * sinh(pi * x) ** 2)

    def integrate(f):
        return quad(
            lambda x: density(x) * f(2 * pi * x), 0, 24, epsabs=1e-13, epsrel=1e-12
        )[0]

    r = m.continuum()
    a = integrate(lambda b: b)
    d = integrate(lambda b: b * b)
    nd = integrate(lambda b: b * b / expm1(b))
    assert r["A"] == pytest.approx(a, rel=2e-13)
    assert r["D"] == pytest.approx(d, rel=2e-13)
    assert r["vacuum_mean"] == pytest.approx(nd / d, rel=2e-13)
    assert 4.27 < r["mode_entropy_slope"] < 4.28 < a


def test_matching_and_blind_subspace():
    # First level has two disjoint frequency bins. One passive mixing of both
    # leaves the thermal mean unchanged if the relative phase alone is changed.
    _, n, _, grad, _ = m.ball.mode_data(1)
    v = np.sqrt(grad)
    b = np.log1p(1 / n)
    target = np.diag(b)
    u = b * v / np.linalg.norm(b * v)
    gain = m.finite(1)["gain"]
    score = gain * np.outer(u, u)
    vals = np.linalg.eigvalsh(target - score)
    assert abs(vals[0]) < 1e-13 and vals[1] > 0
    assert np.linalg.eigvalsh(target - 1.0001 * score)[0] < 0
    np.testing.assert_allclose(score @ v, b * v)
    dark = np.array([u[1], -u[0]])
    assert abs(dark @ score @ dark) < 1e-13 and dark @ target @ dark > 0
    assert np.linalg.norm(u) == pytest.approx(1)
    phases = [v * z for z in product((-1, 1), repeat=2)]
    assert np.mean([w @ score @ w for w in phases]) == pytest.approx(
        m.finite(1)["dephased_score"]
    )
    # Opposite quadratics with a general complex Fourier amplitude cancel.
    g = v * (0.35 + 0.1j * b)
    for op in (target, score):
        change = sum(np.vdot(z, op @ z) for z in (v, g)) - np.vdot(-g, op @ (-g))
        assert change == pytest.approx(m.finite(1)["A"])


def test_thermal_probability_readers():
    r = m.continuum()
    n = r["vacuum_mean"]
    k = np.arange(40)

    def probabilities(power):
        return (
            (n / (1 + n)) ** k
            / (1 + n)
            * exp(-power / (1 + n))
            * eval_laguerre(k, -power / (n * (1 + n)))
        )

    p = probabilities(0.0)
    click = (k > 0).astype(float)

    def contrast(t):
        # Untagged half f and half g at twice the power, minus h.
        return (
            probabilities(2 * t * r["count_slope"]) + probabilities(2 * t * 0.37)
        ) / 2 - probabilities(t * 0.37)

    h = 1e-5
    slope = (4 * contrast(h / 2) - contrast(h)) / h
    assert k @ slope == pytest.approx(r["count_slope"], abs=1e-9)
    assert click @ slope == pytest.approx(r["click_slope"], abs=1e-9)
    assert -np.log(p) @ slope == pytest.approx(r["mode_entropy_slope"], abs=1e-9)
    for label, raw in (("count", k), ("click", click * (1 + n) ** 2)):
        z = r["gain"] * (raw - p @ raw)
        assert z @ slope == pytest.approx(r["A"], abs=2e-9)
        assert p @ (z * z) == pytest.approx(
            r["calibrated_" + label + "_variance"], abs=1e-13
        )


def test_sweep_and_tilted_beam():
    r = m.report()
    saved = json.loads(m.OUT.read_bytes())

    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, list):
            for i, j in zip(x, y, strict=True):
                compare(i, j)
        elif isinstance(x, float):
            assert x == pytest.approx(y, abs=2e-12, rel=1e-12)
        else:
            assert x == y

    compare(r, saved)
    last = 1
    for level, row in r["per_unit_R4_lambda2"].items():
        j = int(level)
        compare(m.finite(j, 18), row)
        assert row["coherent_score"] == pytest.approx(row["A"], rel=2e-13)
        assert row["mode_entropy_slope"] < row["A"]
        assert row["dephased_score"] / row["A"] < row["dephased_fraction_bound"]
        assert abs(row["scalar_residual"]) < last
        assert 0 < m.ball.LIMIT - row["A"] < last
        last = m.ball.LIMIT - row["A"]
    assert last < 0.0082
    for v, beam in zip(
        r["views"], json.loads(m.BEAM.read_bytes())["arms"], strict=True
    ):
        assert v["calibrated_score"] == pytest.approx(
            beam["conditional_entropy"], rel=1e-13
        )
        assert v["calibrated_score"] > v["mode_entropy_slope"] > 0
