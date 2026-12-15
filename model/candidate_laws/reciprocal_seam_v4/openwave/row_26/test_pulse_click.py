"""Check the full-frequency integral, thermal blank and conditional gap independently."""

import json
from math import atanh, log, pi

import numpy as np
import pytest
from scipy.special import roots_legendre, zeta

from . import pulse_click as m


@pytest.mark.parametrize("a", m.pulse.CAPS)
@pytest.mark.parametrize("b", m.pulse.WIDTHS)
def test_fourier_and_blank(a, b):
    r = m.panel(a, b)
    s0, d, _, s, _, h, dt = m.waveform(a, b, 320)
    scale = (s0**2 - d * d) / (2 * s0 * b)
    phase = s + 2 * atanh(d / s0)
    # Integrate |B(x)|² and x|B(x)|² directly with high finite cutoffs.
    nodes, weights = roots_legendre(10)
    x = scale * (np.arange(0, 256, 2)[:, None] + 1 + nodes)
    B = np.exp(1j * np.outer(x, phase)) @ (h * dt)
    integral = abs(B.reshape(x.shape)) ** 2 * scale * weights
    for stop, eps in [(128, 3e-9), (256, 3e-12)]:
        part = integral[: stop // 2]
        assert 2 * pi * part.sum() == pytest.approx(r["A"], rel=eps)
        assert (2 * pi) ** 2 * (part * x[: stop // 2]).sum() == pytest.approx(
            r["D"], rel=eps
        )
    nodes, weights = roots_legendre(32)
    edge = 1.5 * scale
    low = (
        edge
        * weights
        @ abs(np.exp(1j * np.outer(edge * (1 + nodes), phase)) @ (h * dt)) ** 2
    )
    assert (2 * low / integral.sum() - 1) ** 2 == pytest.approx(
        r["phase_flip_fraction"], abs=1e-12
    )
    assert r["phase_flip_fraction"] < 0.00075
    # Taylor expansion of the thermal kernel on the actual compact support.
    # The constant term integrates to zero since h is odd.
    y = (np.subtract.outer(phase, phase) / (2 * pi)) ** 2
    assert y.max() < 0.005
    terms = [0.0] + [(-1) ** i * (2 * i + 1) * zeta(2 * i + 2) for i in range(1, 9)]
    dn = (h * dt) @ np.polynomial.polynomial.polyval(y, terms) @ (h * dt)
    assert dn == pytest.approx(r["DN"], rel=3e-12, abs=1e-18)


def test_probability_derivative_and_grading_control():
    data = m.report()
    stored = json.loads(m.OUT.read_bytes())
    assert data["compact_sha256"] == stored["compact_sha256"]
    assert data["measured_area_gap"] is None
    for key in ("wide", "narrow"):
        for row, saved in zip(data[key], stored[key], strict=True):
            a, b = row["cap"], row["width"]
            for replay in (saved, m.panel(a, b, 224)):
                assert replay == pytest.approx(row, rel=5e-11, abs=1e-16)
            q = 1 / np.cosh(atanh(a))
            mass, moment = m.pulse.energy(b)
            ref = (
                2
                * pi
                * (m.pulse.M0 * mass * (1 - q) - q * moment / (2 * m.pulse.M0))
                / a
            )
            assert row["A"] == pytest.approx(ref, rel=2e-12)
            n = row["vacuum_mean"]
            p = n / (1 + n)

            def change(t):
                return -np.expm1(-t * row["A"] ** 2 / (row["D"] * (1 + n))) / (1 + n)

            step = 1e-5
            slope = (4 * change(step / 2) - change(step)) / step
            assert slope == pytest.approx(row["click_slope"], rel=1e-12)
            assert slope * log((1 - p) / p) == pytest.approx(
                row["entropy_of_bit_slope"], rel=1e-12
            )
            assert ref - row["required_gap"] * slope == pytest.approx(0, abs=2e-10)
            assert ref - log(2) * slope > 11
            assert 6e-10 < p < 2.1e-7
    with pytest.raises(ValueError):
        m.panel(0.01, 0.0125)
