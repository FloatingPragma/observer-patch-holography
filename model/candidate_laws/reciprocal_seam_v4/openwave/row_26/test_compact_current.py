"""Independent propagation of the improved stress on flat and de Sitter slices."""

import json
from math import exp, pi, sqrt

import pytest
from scipy.integrate import quad

from . import compact_current as c


@pytest.mark.parametrize("b", c.WIDTHS)
def test_local_pressure_and_expanding_second_moment(b):
    m, i = c.energy(b)
    r = b / 3
    rho, flow, p = c.radial(0, r, b)
    assert flow == 0 and p == pytest.approx(rho / 3)
    assert rho == pytest.approx(0.5 * (c.odd(r, b) / r) ** 2)
    for t in (c.R / 4, 3 * c.R):

        def moment(k):
            return (
                4
                * pi
                * quad(
                    lambda r: r ** (2 + k) * c.radial(t, r, b)[0],
                    max(0, t - b),
                    t + b,
                    epsabs=2e-13,
                )[0]
            )

        assert moment(0) == pytest.approx(m, rel=2e-10)
        assert moment(2) == pytest.approx(i + m * t**2, rel=2e-10)
        assert c.radial(t, t + 1.5 * b, b) == (0.0, 0.0, 0.0)
    assert c.clock(2 * c.R, b, 3 * c.R) == c.clock(c.R, b, 3 * c.R) == 0.0
    assert c.clock(4 * c.R, b, 3 * c.R) > 0


@pytest.mark.parametrize("b", c.WIDTHS)
def test_static_slice_from_stress_not_entropy(b):
    def integrand(x, power):
        q = sqrt(1 - x * x)
        m = c.M0 / q
        rho, flow, p = c.radial(m - c.M0, m * x, b)
        normal = m**4 * (rho + 2 * x * flow + x * x * p) / (q * q)
        return 4 * pi * x * x * normal * q ** (power - 1)

    measured = c.caps(b)
    # Outside this integration range the entire pulse has zero support.
    edge = 2 * b / c.M0
    assert c.M0 * (1 - sqrt((1 - edge) / (1 + edge))) > b
    for k, name in enumerate(("normal_integral", "static_energy")):
        value = quad(integrand, 0, edge, args=(k,), epsabs=1e-11)[0]
        assert value == pytest.approx(measured[name], rel=1e-10)
    assert measured["held"] == pytest.approx(measured["slopes"][-1], rel=1e-11)
    assert measured["wrong_flat_intercept"] > 1.08 * measured["static_energy"]


def test_two_apertures_counts_and_holdouts():
    receipt = json.loads(c.OUT.read_text())
    for label, b in zip(("wide", "narrow"), c.WIDTHS, strict=True):
        row = receipt[label]
        m, i = c.energy(b)
        assert m == pytest.approx(row["energy"], rel=1e-11)
        y = [c.clock(k * c.R, b) for k in (1, 2, 4, 16)]
        assert y == pytest.approx(row["central_slopes"], rel=1e-11)
        assert c.two(*y[:2]) == pytest.approx(m, rel=1e-11)
        shifted = c.two(c.clock(c.R, b, c.R / 4), c.clock(2 * c.R, b, c.R / 4))
        assert shifted == pytest.approx(m, rel=1e-11)
        assert 4 * y[0] - 17 * y[2] + 4 * y[3] == pytest.approx(0, abs=1e-10)
        assert y[0] == pytest.approx(pi * (c.R * m - i / c.R), rel=1e-11)
        panels = [c.modal(j * c.R, b, order=184) for j in (1, 2)]
        for j, panel in enumerate(panels):
            assert panel == pytest.approx(row["modes"][j], rel=1e-10)
            assert panel["binary"] < panel["slope"] < y[j]
        counted = c.two(*(d["slope"] for d in panels))
        assert counted == pytest.approx(m, rel=1.8e-4)
        assert counted == pytest.approx(row["counted"], rel=1e-10)
        for n in (32, 64, 128):
            assert c.contacts(b, n) == pytest.approx(m, rel=4.2 / n**2)
        assert c.contacts(b, 32, 0) == 0
    assert receipt["narrow_over_wide"]["counted"] == pytest.approx(2, abs=7e-5)
    assert receipt["measured_pull"] is None
    with pytest.raises(ValueError):
        c.modal(c.R, 2 * c.R)


@pytest.mark.parametrize("b", c.WIDTHS)
def test_conditional_exterior_and_missing_lapse(b):
    row = c.caps(b)
    data = row["exterior_forecast"]
    u, v = c.CAPS[0], c.CAPS[-1]
    assert data["clearance"] > 0
    assert data["max_travel_time"] < 0.34
    mu = data["eta_mean_mu"]
    assert mu == pytest.approx(c.M0 * c.energy(b)[0] / 4)

    # Independent first variation of volume between the fixed areal radii.
    def annulus(t):
        return quad(lambda r: 4 * pi * r * r / sqrt(1 - r * r - 2 * t * mu / r), u, v)[
            0
        ]

    h = 1.0e-7
    dv = (annulus(h) - annulus(-h)) / (2 * h)
    y1, _, y2 = row["slopes"]
    expected = 0.5 * (v * y2 / sqrt(1 - v * v) - u * y1 / sqrt(1 - u * u))
    assert dv == pytest.approx(expected, rel=2e-8)

    # A changed lapse exp(t*lambda*r) sqrt(F) leaves these volumes identical.
    def lapse_ratio(t, lam):
        inner, outer = (
            exp(lam * t * r) * sqrt(1 - r * r - 2 * t * mu / r) for r in (u, v)
        )
        return outer / inner

    for lam in (0.0, 1.0):
        slope = (lapse_ratio(h, lam) - lapse_ratio(-h, lam)) / (
            2 * h * lapse_ratio(0, lam)
        )
        assert slope == pytest.approx(
            data["eta_delta_log_ratio"] + lam * (v - u), rel=1e-9
        )
    assert data["eta_delta_log_ratio"] == pytest.approx(8 * mu / 5)
    assert data["eta_inward_corrections"] == pytest.approx([16 * mu, 4 * mu])
