"""At fixed first position law the following displacement has interior."""

import numpy as np
import pytest

from . import cell_radius as radius
from . import cell_settings as s
from . import cell_verify as v


def test_two_independent_kinematic_certificates():
    stored = v.load("settings")
    data = s.decode(stored, v.load("probe"), v.load("clock"))
    replay = s.sample()
    for home, r, record, trial in zip(
        data["panels"],
        v.load("choice")["panels"],
        stored["panels"],
        replay["panels"],
        strict=True,
    ):
        assert home["full_position_singular_lower"] > 0.013
        assert home["joint_singular_lower"] > 0.00048
        assert home["next_mean_ball_radius"] > 1.3e-5
        assert home["velocity_ball_radius_per_reference_unit"] > 1.9e-5
        assert home["joint_singular_lower"] == pytest.approx(r["joint_singular_lower"])
        for key in ("at_first", "at_next"):
            np.testing.assert_allclose(record[key], trial[key], rtol=1e-5)
    # With one duplicate preparation the two most detailed outcomes
    # coincide, leaving fewer rows than the dimension required.
    for column in ("at_first", "at_next"):
        stored["panels"][0][column][0] = stored["panels"][0][column][1]
    with pytest.raises(ValueError, match="cannot be separated"):
        s.decode(stored, v.load("probe"), v.load("clock"))


def test_exact_radius_and_control_by_unread_measurement():
    proof = radius.make()
    assert proof["limiting_word_zero_based"] == 4
    lo, hi = proof["radius_interval"]
    assert 0.0010432 < lo < min(proof["facets"]) < hi < 0.0010433
    np.testing.assert_allclose(
        proof["six_recipes"], v.load("radius")["six_recipes"], rtol=0, atol=1e-14
    )
    _, first, last, forget = v.direct()
    recipes = np.array(proof["six_recipes"])
    assert np.min(recipes) > 0
    np.testing.assert_allclose(recipes.sum(1), 1, atol=1e-14)
    np.testing.assert_allclose((recipes - 0.1) @ first, 0, atol=1e-12)
    np.testing.assert_allclose((recipes - 0.1) @ forget, 0, atol=1e-12)
    assert np.linalg.matrix_rank((recipes - 0.1) @ last, tol=1e-10) == 3
    P = v.load("verify")
    assert P["max_forgotten_law_drift"] < 1e-12
    for home in P["panels"]:
        assert home["first_law_drift_from_counts"] < 5e-7
        assert home["sampled_shift_error"] < 5e-6
        assert home["max_forgotten_mean_shift"] < 1e-12
