from decimal import Decimal

import pytest

from model.cosmology import PLANCK_MATTER_FRACTION, postdictions
from model.executable_model.spherical_carrier import COSMOLOGICAL_CARRIER, SphericalCarrier


def test_exact_carrier_and_neighboring_levels():
    cells = 5 * 2**406
    assert COSMOLOGICAL_CARRIER.census() == {
        "cells": cells,
        "ports": 12 * cells,
        "internal_seams": 30 * cells,
        "shared_gateways": 3 * cells // 2,
        "triangulation_vertices": cells // 2 + 2,
        "base_edge_links": 2**202,
    }
    rates = [
        float(postdictions(SphericalCarrier(level))["conditional_vacuum"]["H_Lambda_km_s_Mpc"])
        for level in (201, 202, 203)
    ]
    assert rates[0] == pytest.approx(2 * rates[1])
    assert rates[2] == pytest.approx(rates[1] / 2)
    assert rates[2] < 34.508 < rates[1] < 94.555 < rates[0]


def test_calibrated_postdictions_and_clock_ancestry():
    result = postdictions()
    vacuum = result["conditional_vacuum"]
    history = result["conditional_dust_history"]
    assert float(vacuum["entropy_nats"]) == pytest.approx(3.369254034e122)
    assert float(vacuum["Lambda_m_minus_2"]) == pytest.approx(1.070822795e-52, abs=0, rel=1e-10)
    assert float(vacuum["horizon_time_Gyr"]) == pytest.approx(17.692009)
    assert float(history["comoving_age_at_a1_Gyr"]) == pytest.approx(13.918252)
    assert float(history["H0_km_s_Mpc"]**2 * (1 - PLANCK_MATTER_FRACTION)) == pytest.approx(
        float(vacuum["H_Lambda_km_s_Mpc"]**2)
    )
    assert "conditional_dust_history" not in postdictions(matter_fraction=None)
    with pytest.raises(ValueError):
        postdictions(matter_fraction=Decimal(1))
