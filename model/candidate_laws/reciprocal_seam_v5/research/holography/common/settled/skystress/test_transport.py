from fractions import Fraction as F

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress import (
    transport,
)


def test_transport():
    data = transport.run()
    assert data["affine_volume_ratio"] == "1/4"
    assert data["tagged"]["determinant"] == "1"
    assert data["reversible_empty_helper"]["r"] == "13/15"
    assert data["radial_translation_input_per_output"] == "28/15"
    for table in data["tagged"]["outside_and_inside"]:
        assert abs(table["Z-1"][2] - 13 / 16) < 1e-12
        assert abs(table["Z1"][2] - 15 / 16) < 1e-12


def test_mark_hidden():
    # Same sharp mixtures with the new source flag erased before control.
    # Swapping independently with probability 1/16 changes the opposite way.
    assert (1 - 2 * F(1, 16)) * F(3, 4) == F(21, 32)
    assert F(1, 16) * 2 == F(7, 8) - F(3, 4)
