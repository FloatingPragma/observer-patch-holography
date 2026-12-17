"""The held electric comparison is decoded before consulting presence."""

import numpy as np
import pytest

from . import cell_verify
from . import dial_motion as m


def test_electric_means_and_fluctuations_at_all_homes():
    raw = m.sample()
    saved = m.b.load("dial_signals")
    for a, b in zip(raw["panels"], saved["panels"], strict=True):
        np.testing.assert_allclose(a["readings"], b["readings"], atol=3e-13, rtol=0)
    decoded = m.run()
    held = np.asarray(decoded["first_receiver_site_probabilities"])
    coherent, start, end, _ = cell_verify.direct()
    np.testing.assert_allclose(held[0], coherent, atol=1e-9, rtol=0)
    recipes = np.vstack([np.full(10, 0.1), m.b.load("cell_radius")["six_recipes"]])
    np.testing.assert_allclose(held[1:, 0], recipes @ start, atol=1e-9, rtol=0)
    np.testing.assert_allclose(held[1:, 1], recipes @ end, atol=1e-9, rtol=0)
    assert decoded["max_l1_between_receivers"] < 1e-9
    assert min(p["third_step_lower"] for p in decoded["receivers"]) > 0.0844
    assert min(p["third_half_difference_lower"] for p in decoded["receivers"]) > 0.00028
    assert decoded["four_volumes"][0]["per_return"][0] > 0.00087
    np.testing.assert_allclose(
        held,
        m.b.load("dial_motion")["first_receiver_site_probabilities"],
        atol=1e-9,
        rtol=0,
    )


def test_impossible_reading_is_rejected():
    u = np.asarray(m.b.load("dial_signals")["panels"][0]["readings"])
    u[0, 0, 5] = -1
    with pytest.raises(ValueError, match="probability"):
        m.decode(u, m.b.load("dial_field")["receivers"][0])
