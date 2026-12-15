"""Check vacuum normalization, response, regional subtraction and exterior equations."""

import json
from math import erfc, exp, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
import sympy as sp

from . import shell_readout as s


def test_independent_spectrum():
    # Var = ∫ω |Fourier(f)|² dω / (4π²) on the central line.
    x, w = s.nodes(220)
    f = sum(s.normalized(x, b) for b in s.p.WIDTHS)
    k, dk = np.polynomial.legendre.leggauss(260)
    omega = (k + 1) * 160 / s.WIDE
    fourier = np.sin(np.outer(omega, x)) @ (w * f)
    estimate = 160 / s.WIDE * ((dk * omega) @ fourier**2) / (4 * pi**2)
    q = s.readout()
    assert q["variance"] == pytest.approx(estimate, rel=2e-8)
    assert q["variance"] == pytest.approx(s.readout(144)["variance"], rel=1e-10)


def test_actual_binary_and_adverse_control():
    # Integrate the shifted Gaussian mixture independently of the slope formula.
    q = s.readout()
    assert q["shifts"][1] / q["shifts"][0] == pytest.approx(sqrt(2), rel=1e-10)
    assert 0.31 < erfc(1 / sqrt(2)) < 0.32
    for shift, slope in zip(q["shifts"], q["threshold_slopes"], strict=True):

        def prob(t):
            def pair(x):
                return sum(
                    exp(-((x + sign * shift * sqrt(t)) ** 2) / 2) for sign in (-1, 1)
                ) / sqrt(2 * pi)

            return quad(pair, 1, np.inf)[0]

        t = 0.0004
        assert (-3 * prob(0) + 4 * prob(t) - prob(2 * t)) / (2 * t) == pytest.approx(
            slope, rel=2e-8
        )
    other = s.readout(coeff=(1, 0))
    assert other["threshold_slopes"][1] < other["threshold_slopes"][0]
    assert (
        max(abs(np.array(s.guide_shift(256)) / sqrt(q["variance"]) - q["shifts"]))
        < 1e-4
    )
    assert s.guide_shift(64, 0) == [0.0, 0.0]


def test_gap_is_fixed_before_drive():
    d = s.report()
    saved = json.loads(s.OUT.read_bytes())
    assert d["source_sha256"] == saved["source_sha256"]
    for i, entry in enumerate(d["predictions"]):
        for idx, r in enumerate(entry["shells"]):
            u, v = r["radii"]
            assert r["energy_from_clock"] == pytest.approx(entry["energy_from_stress"])
            mu = entry["energy_from_stress"] / 4
            vol = quad(lambda x: 4 * pi * x * mu / (1 - x * x) ** 1.5, u, v)[0]
            assert vol == pytest.approx(r["required_eta_volume_slope"])
            gap = r["required_eta_blank_gap"]
            assert gap == pytest.approx(
                d["predictions"][0]["shells"][idx]["required_eta_blank_gap"], rel=1e-10
            )
            assert gap * d["both"]["threshold_slopes"][i] == pytest.approx(vol)
        a, b, c = [r["required_eta_blank_gap"] for r in entry["shells"]]
        assert a + b == pytest.approx(c)
        assert entry["eta_inward"][0] == pytest.approx(4 * entry["eta_inward"][-1])
    with pytest.raises(ValueError):
        s.shell(0.5, 0.25)


def test_spherical_constraint_without_static_assumption():
    # Compute the two-dimensional connection independently. For the warped
    # product h+r²dΩ², G_ab = -2 Hess r/r + h_ab(2Δr/r+(|dr|²-1)/r²).
    t, r = sp.symbols("t r", positive=True)
    mass = sp.Function("mu")(t, r)
    phi = sp.Function("phi")(t, r)
    f = 1 - r * r - 2 * mass / r
    h = sp.diag(-sp.exp(2 * phi) * f, 1 / f)
    # Only Γ^r_ab is needed since r is the areal coordinate.
    hess = sp.Matrix(
        2,
        2,
        lambda a, b: -f
        * (h[1, b].diff((t, r)[a]) + h[a, 1].diff((t, r)[b]) - h[a, b].diff(r))
        / 2,
    )
    mixed = sp.diag(1 / h[0, 0], f) * hess
    eq = -2 * mixed / r + sp.eye(2) * (2 * mixed.trace() / r + (f - 1) / r**2 + 3)
    assert sp.simplify(eq[0, 0] + 2 * mass.diff(r) / r**2) == 0
    assert sp.simplify(eq[1, 0] - 2 * mass.diff(t) / r**2) == 0
    assert sp.simplify(eq[1, 1] - eq[0, 0] - 2 * f * phi.diff(r) / r) == 0
