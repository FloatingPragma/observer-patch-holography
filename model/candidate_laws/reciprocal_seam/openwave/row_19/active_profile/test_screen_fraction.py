"""Independent local price and observer-frame checks on the aperture assay."""

from fractions import Fraction as Q
import json
from math import isclose, log, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_19.active_profile import (
    aperture_wedge,
    joint_rates,
    screen_fraction as screen,
)

HERE = screen.HERE


def test_exact_deficit_and_pilot_accounting():
    p = 1 / 15
    for x in (0.02, 0.07, 0.5):
        divergence = x * log(x / p) + (1 - x) * log((1 - x) / (1 - p))
        area = (2 - x) * log(7)
        inside = -x * log(x) - (1 - x) * log((1 - x) / 2)
        assert isclose(divergence, log(105) - area - inside, abs_tol=1e-14)
    for target in (1e-6, 1e-12, 1e-20):
        for sign in (-1, 1):
            d = screen.kl_displacement(p, target, sign)
            assert d * sign > 0
            assert isclose(screen.kl_cost(p, d), target, rel_tol=1e-12)
            assert isclose(abs(d), sqrt(2 * target * p * (1 - p)), rel_tol=0.003)


def test_same_wedge_and_two_gains():
    report = json.loads((HERE / "aperture-wedge.json").read_text())
    panel = json.loads((HERE / "screen-fraction.json").read_text())["panel"]
    assert report["manifest_sha256"] == panel["manifest_sha256"]
    assert panel["accepted"] == 105
    assert Q(panel["variance_fixing_total"]) < Q(panel["free_variance"])
    small, big, other = panel["cards"]
    assert Q(small["mean_work"]) - Q(big["mean_work"]) == Q(965, 84)
    assert other["mean_work"] == big["mean_work"]
    for row, word in zip(report["readings"], panel["cards"], strict=True):
        area = word["opposite_area"]
        assert row["area_in_hexagons"] == area
        assert row["closed"] == word["closed"]
        assert area + word["companion_area"] == 3
        data = np.array([row["at_launch"], row["after_step_times_18"]], dtype=float)
        assert np.linalg.matrix_rank(data) == area
        assert all(abs(Q(d)) == area - 1 for d in row["minors"])
        a, b = 1.25, 1.75
        gain = np.diag([a, b])
        assert isclose(
            abs(np.linalg.det(data[:, :2] @ gain)), a * b * (area - 1), abs_tol=1e-12
        )


def test_stress_weights_and_bearing():
    # Columns are radial-77, radial-54, 77-54 and unchanged scalar.
    tilt = np.array([[1, 1, 1, 1], [0, 0, 0, -1], [0, 0, -0.75, -1], [1, -1, 0, 0]])
    weights = np.linalg.solve(tilt, [1, 0, 0, 0])
    np.testing.assert_array_equal(weights, [0.5, 0.5, 0, 0])
    assert weights @ [-0.5, -0.5, 0.25, -1] == -0.5
    arms = np.array([[1, 0, 0], [-0.5, sqrt(3) / 2, 0], [-0.5, -sqrt(3) / 2, 0]])
    for beta in (np.array([0.5, 0.4, 0.2]), np.array([-0.5, 0.2, 0.3])):
        mask = aperture_wedge.projection(arms, beta)
        gamma2 = 1 / (1 - beta @ beta)
        assert isclose(mask["radial_pair"], gamma2 * (1 - beta[0] ** 2 / 2))
        assert not isclose(mask["radial_pair"], mask["outer_pair"])
    table = screen.decoder_controls()
    assert table[0]["number_current"] != table[1]["number_current"]


def test_held_determinants_match_exterior_receivers():
    data = json.loads((HERE / "held-wedge.json").read_text())
    assert data["determinant_checks"] == 72
    assert [x["receiver"] for x in data["probes"]] == [57, 58, 56, 9]
    for probe in data["probes"]:
        assert [x["area"] for x in probe["readings"]] == [1, 2, 2]
        for row in probe["readings"]:
            first, second = (
                np.array(row[key], dtype=int) for key in ("first", "second")
            )
            assert sum(first) == sum(second) == 0
            np.testing.assert_array_equal(
                abs(np.cross(first, second)), np.full(3, row["area"] - 1)
            )


def test_orbit_light_identity():
    data = json.loads((HERE / "screen-fraction.json").read_text())
    units = data["absolute_units"]
    assert units["c6_optical"]["optical_tick_over_planck"] == 1
    assert units["ordinary_eta"]["converse_gravity_over_G"] == 1
    assert units["two_pixels"]["optical_tick_over_planck"] < 0.80
    assert data["conditional_clock"] == "ordinary_eta"
    assert units["ordinary_eta"]["optical_tick_over_planck"] > 1.22
    for orbit in data["galaxies"].values():
        baryon = orbit["point_mass_kms"] ** 2
        v2 = orbit["trials"]["divergence_positive"]["extra_v2_kms2"]
        pair = orbit["paired_rate_speed_kms"] ** 2
        assert isclose((pair - baryon) / v2, 0.5, rel_tol=1e-8)
        for row in orbit["required_stress_on_positive_branch"]:
            lens = row["lensing_to_cold_fraction"]
            dynamic = 1 + row["radial_pressure_to_density"]
            assert isclose(2 * lens - dynamic, 1, rel_tol=1e-9)
    for name, prediction in data["paired_rate_shear"].items():
        model = data["forecast"]
        # Baryons do not get the pressure multiplier of the residual.
        cold = np.array(model["free_variance"]["shear"][name]["predicted_bins"])
        bare = np.array(model["variance_fixing_57_77"]["shear"][name]["predicted_bins"])
        np.testing.assert_allclose(
            prediction["predicted_bins"], bare + 0.75 * (cold - bare), rtol=1e-8
        )


def test_unique_records_and_fresh_coincidences():
    data = joint_rates.run()
    assert data["small_prefix_tests"] == 125
    for row in data["controls"]:
        gains = {k: Q(v) for k, v in row["gains"].items()}
        assert (
            gains["joint_complete"]
            < gains["second_column_only"]
            < gains["product_count"]
            < gains["unique_complete"]
        )
        measured = [
            Q(x["gate_control"]["normalized_fresh_slope"]) for x in row["counts"]
        ]
        assert sum(measured) / 2 == gains["product_count"]
    for row in data["transmitted_rate_check"]:
        assert abs(row["fresh_coincidence_slope"] - row["measured_gain"]) < 2e-7
        assert abs(row["recovered_slope"] - row["measured_gain"]) > 0.09
