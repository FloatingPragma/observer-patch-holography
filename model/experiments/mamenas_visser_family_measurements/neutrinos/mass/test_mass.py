import json
from copy import deepcopy

import numpy as np

from model.experiments.mamenas_visser import defect_field as field
from model.experiments.mamenas_visser_family_measurements.neutrinos.mass import (
    __main__ as study,
)


def test_real_space_fringe_propagation_and_exact_zero_flux_control():
    pair = (1, 2)
    phi = study.controls()["P5"]
    coin, gap = study.coin_at(np.sqrt(phi), 0)
    position = np.arange(study.N)
    psi = sum(
        np.exp(2j * np.pi * n * position / study.N)[:, None]
        * study.select_mode(n, coin)[0]
        for n in pair
    ) / np.sqrt(2 * study.N)
    for routed in (False, True):
        early, late = study.position_densities(pair, coin, routed)
        sheet = psi[:, None, None, :]
        for tick in range(1, study.TICKS + 1):
            sheet = field.sheet_step(
                sheet, coin, routed=routed, reverse_order=tick % 2 == 0
            )
        np.testing.assert_allclose(
            late, np.sum(abs(sheet[:, 0, 0]) ** 2, axis=1), rtol=0, atol=1e-14
        )
        if not routed:
            np.testing.assert_allclose(early, late, atol=1e-15, rtol=0)
        else:
            weight = np.exp(2j * np.pi * (pair[1] - pair[0]) * position / study.N)
            phase = np.angle(np.dot(late, weight) * np.conj(np.dot(early, weight)))
            expected = (
                study.speed_ratio(gap / study.DT, pair)
                * study.TICKS
                * 2
                * np.pi
                * (pair[1] - pair[0])
                / study.N
            )
            assert abs(phase - expected) < 1e-12


def test_principal_band_order_and_source_key_offset():
    menu = study.controls()
    for dt_sq, code in zip(study.PLANTS, study.CODES, strict=True):
        _, g = study.coin_at(np.sqrt(menu[code]), 0)
        assert abs((g / study.DT) ** 2 - dt_sq) < 1e-9
    for pair in study.PAIRS:
        seq = [study.speed_ratio(m, pair) for m in np.linspace(0, 4, 33)]
        assert np.max(np.diff(seq)) < 0


def test_recover_mass_from_detector_counts_and_predict_held_momentum():
    data = json.loads(study.RECEIPT.read_text())
    assert data["phase_only_offset_max_discrepancy"] < 1e-12
    assert data["number_of_primary_bounds"] <= data["primary_cap"]
    for lab in data["labs"]:
        assert sum(lab["accepted_clock"]) == 64
        assert all(lo < 1 < hi for _, lo, hi in lab["null_speeds_point_low_high"])
        for code, specification in data[
            "source_key_opened_after_dispersion_fit"
        ].items():
            # The flight reader has no access to the program setpoint or its zero momentum gap.
            fit = study.fit(lab["flight_banks"][code], lab["null_banks"])
            est = fit["fit_from_first_two"]
            true = np.sqrt(specification["supplied_mass_squared"])
            assert fit["joint_mass_interval"][0] < true < fit["joint_mass_interval"][1]
            assert abs(est - lab["fits"][code]["fit_from_first_two"]) < 2e-10
            assert (
                abs(
                    fit["held_speed_prediction"]
                    - fit["measurements"][2]["speed_over_null"]
                )
                < 0.0005
            )
            pred = lab["after_unblinding"]["repair_forecasts"][code]
            assert (
                pred["prediction_interval"][0] < true < pred["prediction_interval"][1]
            )
            assert abs(pred["predicted_mass_from_raw_swap_counts"] - est) < 0.002
            for row in lab["flight_banks"][code]:
                assert all(
                    sum(v) == study.SHOTS for v in row["position_at_release_and_cut"]
                )
        for d in lab["native_only"]["measurements"]:
            assert d["speed_interval"][0] < 0 < d["speed_interval"][1]
            assert "mass_interval" not in d
        c_lo, c_hi = lab["after_unblinding"]["common_squared_offset_interval"]
        assert 0.95 < c_lo < 1 < c_hi < 1.045


def test_one_solar_anchor_transfers_to_both_offsets():
    physical = study.physical
    record = json.loads(study.RECEIPT.read_text())
    for lab, saved in zip(
        record["labs"], record["physical_comparison"]["readers"], strict=True
    ):
        forecast = physical.predict(lab["fits"], study.CODES, physical.SOLAR)
        for triplet, prediction in forecast["held_delta31_eV2"].items():
            np.testing.assert_allclose(
                prediction, saved["held_delta31_eV2"][triplet], atol=1e-12, rtol=0
            )
            _, lo, hi = prediction
            assert lo < physical.SOLAR[0] * (1.9 / 0.8) < hi < physical.ATMOSPHERIC[1]
        # Doubling only each held guide gap leaves the solar scale intact. The
        # altered guide masses stay inside the declared detector band.
        fits = deepcopy(lab["fits"])
        for lightest, heaviest in (
            (study.CODES[0], study.CODES[2]),
            (study.CODES[3], study.CODES[5]),
        ):
            first = fits[lightest]["fit_from_first_two"] ** 2
            third = fits[heaviest]["fit_from_first_two"] ** 2
            new_mass = np.sqrt(first + 2 * (third - first))
            assert new_mass < study.MASS_DOMAIN[1]
            fits[heaviest] = {
                "fit_from_first_two": new_mass,
                "joint_mass_interval": [new_mass] * 2,
            }
        arithmetic_control = physical.predict(fits, study.CODES, physical.SOLAR)
        np.testing.assert_equal(
            arithmetic_control["eV2_per_chart_mass_squared"],
            forecast["eV2_per_chart_mass_squared"],
        )
        for triplet, (point, _, _) in arithmetic_control["held_delta31_eV2"].items():
            assert abs(point - 2 * forecast["held_delta31_eV2"][triplet][0]) < 1e-16


def test_source_mixtures_and_spectator_representation_are_distinct_questions():
    record = json.loads(study.RECEIPT.read_text())
    for lab in record["labs"]:
        for bank in lab["source_tag_to_guide_counts"].values():
            for row in bank:
                assert sum(row) == study.SHOTS
                assert min(row) / sum(row) > 0.07
    gauge = study.gauge_visibility(study.controls())
    assert max(gauge["held_position_probability_max_change"].values()) < 1e-14
    assert len(gauge["held_position_probability_max_change"]) == 3
