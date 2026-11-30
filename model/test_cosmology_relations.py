import math
from decimal import Decimal

import pytest

from model.cosmology_relations import relations
from model.executable_model.spherical_carrier import SphericalCarrier


def test_geometric_route_is_independent_of_the_pixel():
    first = relations(pixel=Decimal("1.6309682414"))
    second = relations(pixel=Decimal("1.6"))
    assert first["geometry"] == second["geometry"]
    assert float(first["geometry"]["Lambda_times_cell_area"]) == pytest.approx(12 * math.pi / (5 * 2**406))
    assert float(first["geometry"]["H_Lambda_per_cell_tick"]) == pytest.approx(1.2331923e-61, rel=1e-7)


def test_rigid_amplitude_moves_by_four_between_levels():
    here = relations()["rigid_amplitude"]["Omega_Lambda_h2"]
    below = relations(SphericalCarrier(201))["rigid_amplitude"]["Omega_Lambda_h2"]
    assert float(here) == pytest.approx(0.305449, abs=5e-7)
    assert float(below / here) == pytest.approx(4)


def test_clock_drift_bounds_the_equation_of_state():
    drift = relations()["capacity_drift"]
    assert float(drift["dlnN_dlnalpha"]) == pytest.approx(0.0079303, rel=1e-4)
    assert float(drift["w0_plus_1"]) == pytest.approx(3.87e-11, rel=1e-2)
    assert float(drift["w0_plus_1_sigma"]) == pytest.approx(4.26e-11, rel=1e-2)
    assert float(drift["alpha_rate_for_w0_plus_1_of_quarter_per_year"]) == pytest.approx(6.46e-9, rel=1e-2)
