"""Checks of the short-window criterion and the two-face inference."""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, roots_chebyu, roots_genlaguerre

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import shared_patch as pair
import short_window as window


def saved(name):
    return json.loads((ROOT / "receipts" / (name + ".json")).read_text())


def test_short_time_quotients_and_shifted_control():
    actual = window.report()
    stored = saved("short_window")
    assert stored["domain"] == actual["domain"]
    x, p = roots_genlaguerre(128, 7)
    for got, ref in zip(actual["readings"], stored["readings"], strict=True):
        for name, value in got.items():
            if isinstance(value, float):
                assert value == pytest.approx(ref[name])
            else:
                assert value == ref[name]
        n = got["degree"]
        assert (
            got["finite_rate"]
            < got["upper_at_stated_precision"]
            < F(got["strict_ceiling"])
        )
        assert got["reverse_filter_rate"] > 8
        # Check by direct quadrature in the positive spectral variable.
        eps = float(F(got["step"]))
        for sign, key in [(1, "finite_rate"), (-1, "reverse_filter_rate")]:
            z = sign * np.sin(eps * x) / eps
            f = sum((n + 1 - j) * eval_genlaguerre(j, 7, z) for j in range(n + 1))
            energy = (p * x) @ f**2 / (p @ f**2)
            assert energy == pytest.approx(got[key], rel=1e-8)
        assert F(got["span"]) <= F(1, 4)
    assert stored["readings"][-1]["digits_sufficient"] == 79
    # A common energy shift preserves every magnitude. Correcting the
    # phase of the filter by the same amount moves the quotient by m.
    m = 3.25
    t = np.arange(9) / 16
    f = np.array([complex(*c) for c in window.weights(4, F(1, 16))])
    phase = np.exp(1j * np.outer(x, t))
    shifted = np.exp(1j * np.outer(x + m, t))
    np.testing.assert_allclose(abs(p @ phase), abs(p @ shifted), rtol=1e-12)
    a = phase @ f
    b = shifted @ (f * np.exp(-1j * m * t))
    assert np.sum(p * (x + m) * abs(b) ** 2) / np.sum(p * abs(b) ** 2) == pytest.approx(
        m + np.sum(p * x * abs(a) ** 2) / np.sum(p * abs(a) ** 2), abs=1e-7
    )


def test_refining_delays_and_drop_phase():
    c = window.weights(6, F(1, 4096))
    v, e, _ = window.quotient(c, F(1, 4096))
    assert float(e / v) == pytest.approx(40 / 11, abs=0.0002)
    assert window.ideal(40) == F(40, 45)
    with pytest.raises(ValueError):
        window.weights(2, 0)


def test_haar_kinetic_and_lower_complement():
    assert pair.moment(1, 1, 1) == F(1, 16)
    assert pair.moment(0, 0, 2) == F(1, 4)
    assert pair.apply({(1, 1, 0): 1}, 0) == {(1, 1, 0): 26, (0, 0, 1): -2}
    assert pair.apply({(0, 0, 1): 1}, 0) == {(0, 0, 1): 18}
    assert pair.inertia(4, 6, 26) == 3
    with pytest.raises(ValueError):
        pair.inertia(1, 6, 27)
    for a in pair.labels(24):
        assert 2 * pair.electric(*a) >= 5 * sum(a) ** 2 + 16 * sum(a)


def test_discharged_input_and_mismatched_observers():
    data = saved("shared_inputs")
    new = pair.prepare()
    for lab in ("observer_1", "observer_10"):
        assert all(abs(data[lab][k] - v) <= 1 for k, v in new[lab].items())
        lo, hi = pair.infer(data[lab])
        assert lo < 6 < hi
        assert pair.infer(data[lab], True)[0] > F(6008, 1000)
    data["observer_1"]["neighbour"] = 0
    with pytest.raises(ArithmeticError):
        pair.predict(data)
    with pytest.raises(ValueError):
        pair.infer({"electric": 1, "home": 0, "neighbour": 0})


def direct(degree):
    """Separate Haar quadrature and gradient form, without action coefficients."""
    xx, wx = roots_chebyu(degree + 3)
    u, w = np.polynomial.legendre.leggauss(degree + 3)
    xyz = np.meshgrid(xx, xx, u, indexing="ij")
    x, y, r = [v.ravel() for v in xyz]
    z = x * y + np.sqrt((1 - x * x) * (1 - y * y)) * r
    weight = (wx[:, None, None] * wx[None, :, None] * w).ravel() * 2 / np.pi**2

    def derivative(i, j, k):
        return x**i * y**j * z**k if min(i, j, k) >= 0 else np.zeros_like(x)

    tags = pair.labels(degree)
    columns = np.stack([derivative(*a) for a in tags], axis=1)
    parts = np.stack(
        [
            np.stack(
                [
                    a[i] * derivative(*(k - (s == i) for s, k in enumerate(a)))
                    for a in tags
                ],
                axis=1,
            )
            for i in range(3)
        ]
    )
    metric = np.array(
        [
            [4 * (1 - x * x), z - x * y, 3 * (y - x * z)],
            [z - x * y, 4 * (1 - y * y), 3 * (x - y * z)],
            [3 * (y - x * z), 3 * (x - y * z), 6 * (1 - z * z)],
        ]
    )
    h = columns.T @ (columns * (6 * weight * (2 - x - y))[:, None])
    for i in range(3):
        for j in range(3):
            h += parts[i].T @ (parts[j] * (weight * metric[i, j])[:, None])
    g = columns.T @ (columns * weight[:, None])
    e, v = eigh(h, g)
    states = columns @ v
    vac = states[:, 0]
    excited = states[:, 1:]
    cross = ((vac * weight * x) @ excited) * ((vac * weight * y) @ excited)
    return e[1:3] - e[0], cross @ np.exp(-0.5 * (e[1:] - e[0]))


def test_two_gaps_and_the_unused_cross_reading():
    data = saved("shared_inputs")
    proof = pair.predict(data)
    ref = saved("shared_patch")
    assert proof["domain"] == ref["domain"]
    for key, value in ref.items():
        if key != "domain":
            np.testing.assert_allclose(value, proof[key], rtol=0, atol=5)
    gaps, delayed = direct(6)
    for x, (lo, hi) in zip(gaps, proof["first_gaps"], strict=True):
        assert lo / 1e10 < x < hi / 1e10
    lo, hi = proof["cross"]
    assert 0 < lo / 1e10 < delayed < hi / 1e10
    # Two independent squares give zero, at every coupling.
    assert lo > 100000


def test_individual_grids_and_joint_reading():
    import two_clocks as dual

    data = dual.report()
    assert data == saved("two_clocks")
    assert F(data["signed_real_lower_bound_before_readout_error"]) > F(9, 25)
    # Integrate directly over the independent bits and the uniform part.
    # No band formula, continuum Fourier factor or folded weights used.
    roots, weights = np.polynomial.legendre.leggauss(64)
    a, b = 2 * np.pi, np.sqrt(2) * np.pi
    x = (roots + 1) * b / 4

    def compare(t):
        from itertools import product

        values = np.zeros((2, 2), dtype=complex)
        for row in product((0, 1), repeat=4):
            y = x + a * sum(row[:2]) + b * sum(row[2:])
            wave = weights * np.exp(1j * t * y) / 16
            values[sum(row) % 2] += (wave.sum(), wave @ y)
        return values

    for step in (1, np.sqrt(2)):
        for k in range(-12, 13):
            even, odd = compare(k * step)
            np.testing.assert_allclose(even, odd, rtol=0, atol=2e-12)
    t = 6 * np.sqrt(2) - 8
    for tag, z in zip(("even_complex", "odd_complex"), compare(t)[:, 0], strict=True):
        np.testing.assert_allclose([z.real, z.imag], data[tag], rtol=0, atol=1e-10)
    for delta in (-0.005, 0, 0.005):
        even, odd = compare(t + delta)[:, 0]
        assert even.real > 0.36 and odd.real < -0.36
