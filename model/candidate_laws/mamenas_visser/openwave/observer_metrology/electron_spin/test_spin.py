"""The two high-spin controls reproduce different subsets of the doublet records."""
import numpy as np

from . import angular
from .__main__ import N, field_counts


def test_two_lifts_and_the_intermediate_spatial_angle():
    menu, arms = angular.preparations(np.array([1., 0., 0.]))
    character = np.array([row["character"] for row in menu])
    def weight(x):
        return np.dot(character, x[:, 0] - x[:, 1]) / 60

    half, held_half = arms["spin_half"]
    high, held_high = arms["higher_spin_doublet"]
    three, _ = arms["spin_three_halves"]
    np.testing.assert_allclose(high, half, atol=2e-12)
    assert held_half > .94 and held_high < -.10
    np.testing.assert_allclose([weight(half), weight(high), weight(three), weight(arms["returned_material"][0])],
                               [1., 1., 0., 0.], atol=2e-12)
    eye = next(i for i, r in enumerate(menu) if r["angle_degrees"] == 0)
    assert abs(three[eye, 1] + 1) < 1e-12


def test_charge_cannot_decide_the_local_spin_coupling():
    readings = field_counts(np.random.default_rng(971307), .91)
    for key, gain in (("disconnected", 0), ("coupled_control", 1)):
        r = readings[key]
        lo, hi = r["charge_in_loop_units"]["interval"]
        assert lo < -1 < hi
        lo, hi = r["local_spin_gain"]["interval"]
        assert lo < gain < hi
        for setting in r["settings"].values():
            assert all(sum(t) == N for m in setting.values() for t in m["XY_counts"])
