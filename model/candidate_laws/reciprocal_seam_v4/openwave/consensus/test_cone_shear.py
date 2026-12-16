"""Independent geometry, coordinate and resolution controls for the light test."""

import json

import pytest
import sympy as s

from . import cone_shear as c

m, x, y, z = coords = c.COORDS
eta = s.diag(-1, 1, 1, 1)


def einstein_mixed(h, i, curved):
    # Off-diagonal Ricci of eta+h including the background conformal term.
    def connection(a, b, d):
        return (
            eta[a, a]
            * (
                h[a, b].diff(coords[d])
                + h[a, d].diff(coords[b])
                - h[b, d].diff(coords[a])
            )
            / 2
        )

    flat = sum(
        connection(a, i, 3).diff(v) - connection(a, i, a).diff(z)
        for a, v in enumerate(coords)
    )
    return s.expand(flat - (2 * connection(0, i, 3) / m if curved else 0))


def test_rays_and_sensitivity():
    assert all((k.T * eta * k)[0] == 0 for k in c.rays())
    assert c.inverse().rank() == 8
    # Coefficients of the independent third derivatives span six dimensions.
    w = s.Matrix(list(c.weights(False).values()))
    assert w.rank() == 6
    # No fixed bearing of this eight can be removed.
    assert all(any(w[:, j]) for j in range(8))
    assert 184 < c.flat_error() < 185


@pytest.mark.parametrize("curved", [False, True])
def test_supplied_source_and_gauge(curved):
    a = m if curved else 1
    h = c.control(curved)
    assert einstein_mixed(h, 1, curved) == -(a**2) * y / 2
    assert einstein_mixed(h, 2, curved) == a**2 * x / 2
    xi = s.Matrix(
        [x * y * m * z**2, m**2 * x * y * z, x**3 * y * z**2, y**3 * m**2 * z]
    )
    d = xi.jacobian(coords)
    chart = d + d.T + (m * x * y**2 * z + 3) * eta
    for pert, value in ((chart, 0), (h + chart, 1), (chart - h, -1)):
        assert c.recover(c.readouts(pert), curved) == value


@pytest.mark.parametrize("curved", [False, True])
def test_arbitrary_components(curved):
    # One independent function per entry tests all differential coefficients.
    h = s.Matrix(4, 4, lambda i, j: s.Function(f"h{min(i, j)}{max(i, j)}")(*coords))
    curl = einstein_mixed(h, 2, curved).diff(x) - einstein_mixed(h, 1, curved).diff(y)
    predicted = c.recover(c.readouts(h), curved)
    assert s.expand(predicted * (m**2 if curved else 1) - curl) == 0


def test_annulus_and_receipt():
    stored = json.loads(c.OUT.read_text())
    assert abs(stored["source_per_area"] - 1) < 1e-12
    assert stored["same_front"] == 0
    for name, curved in (("flat", False), ("de_sitter", True)):
        data = stored[name]
        assert abs(data["four_bearings"]["reading"] - 1) < 1e-8
        assert abs(data["chart_only"]) < 1e-8
        assert data["supplied_unit_control"] == 1
        assert 0.0047 < data["four_bearings"]["plateau_margin"] < 0.0048
        assert data["four_bearings"]["error_gain"] > 5000000
        for value in (-2, 0, 0.7):
            held = c.ring(curved, order=14, strength=value, gauge=3)
            assert abs(held["reading"] - value) < 1e-8
