"""Check the finite transfer, held reader receipts, calibration ancestry and native null."""

import json

import numpy as np
import pytest

from model.experiments.seam_program.clocked_field import eigenphase
from model.experiments.mamenas_visser_family_measurements.scalar_boson.mass.__main__ import (
    ALPHA, BOOKING_SHOTS, EQUAL, FIELD_SHOTS, FILE, FIT_MODES, HIGGS_GEV, HIGGS_SIGMA_GEV,
    LOTS, MAX_BANKS, PHASE_SHOTS, SIZES, bank_count, check_compiler, infer_phase, intersects,
    inverse_symbol, line_fit, period, prefix_at, spatial_symbol,
)


@pytest.fixture(scope="module")
def results():
    return json.loads(FILE.read_text())


def test_full_compiled_word_and_independent_analytic_phase():
    check = check_compiler()
    assert (check["shape"], check["fourier_blocks"], check["slots"]) == ([2, 2, 2, 3], 24, 192)
    assert max(check["full_word_error_norm"], check["largest_fourier_column_error"]) < 1e-10
    for size in SIZES:
        for mode in ((1, -2, 0, 1), (0, 1, 2, -1), (0, 0, 0, 0)):
            k = 2 * np.pi * np.array(mode) / size
            matrix = period(k)
            assert np.allclose(matrix.conj().T @ matrix, np.eye(8), atol=1e-13)
            for periods in (2, 8, 20):
                amplitude = np.vdot(EQUAL, np.linalg.matrix_power(matrix, periods) @ EQUAL)
                assert abs(amplitude - np.cos(periods * eigenphase(k))) < 1e-13


def test_exact_finite_dispersion_and_interval_inversion():
    for size in SIZES:
        for order in LOTS.values():
            phases = [eigenphase(2 * np.pi * np.array([*mode, order]) / size) for mode in FIT_MODES]
            line = line_fit(size, [(p, p + np.array([-1e-12, 1e-12])) for p in phases])
            assert abs(line["slope"] - 0.25) < 1e-13
            true_b = np.sin(np.pi * order / size)**2
            assert line["signed_intercept_interval"][0] <= true_b <= line["signed_intercept_interval"][1]
            assert abs(line["signed_intercept"] - true_b) < 1e-13
            for mode in ((0, 0, 0), (0, 1, 2)):
                predicted = inverse_symbol(true_b + 0.25 * spatial_symbol(size, mode))
                true = eigenphase(2 * np.pi * np.array([*mode, order]) / size)
                assert abs(predicted - true) < 1e-14


def test_phase_alias_requires_an_early_read():
    with pytest.raises(ValueError, match="branch"):
        infer_phase([{"ticks": 8, "yes": FIELD_SHOTS, "trials": FIELD_SHOTS}])


def test_independent_receipts_cover_every_hold_and_booked_clock(results):
    assert ALPHA * MAX_BANKS == pytest.approx(0.01)
    assert bank_count(results["labs"]) == results["independent_binomial_or_swap_banks"] == 348
    assert bank_count(results["labs"]) <= MAX_BANKS
    assert len({lab["seed"] for lab in results["labs"]}) == 2
    assert len({lab["clock_tape"]["interval_echo_seed"] for lab in results["labs"]}) == 2
    for lab in results["labs"]:
        trace = lab["clock_tape"]
        for size, mesh in lab["meshes"].items():
            first, split = mesh["clocks"]["one"], mesh["clocks"]["two"]
            assert first["services_per_accepted_tick"] == 1 and split["services_per_accepted_tick"] == 2
            assert split["stock_phi_per_tick_interval"][1] < first["stock_phi_per_tick_interval"][0]
            assert intersects(first["chart_time_per_tick_interval"], split["chart_time_per_tick_interval"])
            for hand in mesh["clocks"].values():
                stock = hand["stock_plus_banks"]
                assert stock["aa"]["yes"] == stock["bb"]["yes"] == BOOKING_SHOTS
                assert hand["frozen_phi_per_service"] == 4 * (1 - stock["ab"]["yes"] / BOOKING_SHOTS)
                assert all(b["trials"] == PHASE_SHOTS for b in hand["phase_quadratures_after_8_accepted_ticks"])
            for key, lot in mesh["lots"].items():
                assert lot["rest_phase_intervals_agree"]
                assert lot["held_private_translation"]["admitted_in_enrolled_range_minus3_to3"] == [LOTS[key]]
                banks = [*lot["training_banks_by_momentum"][0], *lot["training_banks_by_momentum"][1],
                         *lot["held_rest_banks"]]
                for held in (lot["held_off_axis"], lot["held_out_of_plane"]):
                    assert held["compatible"]
                    banks.append(held["bank"])
                for bank in banks:
                    assert bank["trials"] == FIELD_SHOTS
                    bits = prefix_at(trace, bank["ticks"])
                    assert len(bits) == bank["public_opportunity"] and sum(bits) == bank["ticks"]
                a, b = lot["by_hand"]["one"], lot["by_hand"]["two"]
                assert intersects(a["omega0_interval"], b["omega0_interval"])
                assert intersects(a["mass_interval"], b["mass_interval"])
                for hand in (a, b):
                    assert hand["speed_interval"][0] <= 0.5 <= hand["speed_interval"][1]
            zero = mesh["lots"]["B"]
            assert zero["dispersion_fit"]["signed_intercept_interval"][0] <= 0
            assert all(row["yes"] == FIELD_SHOTS for row in zero["held_rest_banks"])
            for hand in zero["by_hand"].values():
                assert 0 < hand["held_zero_momentum_interval"][1] < 0.006


def test_physical_calibration_uses_separate_rest_banks_and_common_time(results):
    assert results["conditional_physical_input"]["H_mass_GeV"] == HIGGS_GEV == 125.13
    assert HIGGS_SIGMA_GEV == 0.11
    for lab in results["labs"]:
        for mesh in lab["meshes"].values():
            anchor = mesh["lots"]["A"]
            calibration = mesh["higgs_scale_scenario"]
            assert set(calibration) == {"B", "C", "D"}
            for key, row in calibration.items():
                # Either hand gives the same ratio when both readings use its clock.
                for hand in ("one", "two"):
                    from_clock = mesh["lots"][key]["by_hand"][hand]["held_zero_momentum_omega0"]
                    from_clock /= anchor["by_hand"][hand]["omega0"]
                    assert from_clock == pytest.approx(row["held_rest_energy_ratio"])
                assert row["conditional_GeV"] == pytest.approx(HIGGS_GEV * row["held_rest_energy_ratio"])
                scaled = row["counting_interval_GeV_at_central_anchor"]
                assert np.allclose(scaled, HIGGS_GEV * np.array(row["counting_ratio_interval"]))
                outer = row["envelope_GeV_for_one_sigma_anchor_range"]
                assert outer[0] <= scaled[0] <= scaled[1] <= outer[1]
            for key, ratio in (("C", 2.0), ("D", 1.0)):
                assert intersects(calibration[key]["counting_ratio_interval"], [ratio, ratio])


def test_native_source_impulse_has_compatible_disjoint_counts(results):
    for lab in results["labs"]:
        off, on = [lab["native_null"][key] for key in ("isotropic_off", "isotropic_pure")]
        for rows in (off, on):
            assert [x["tick"] for x in rows] == [0, 1, 2]
            for row in rows:
                assert row["phi_interval"][0] == 0.0
                assert all(b["trials"] == FIELD_SHOTS for b in row["plus_banks"].values())
        assert off[0]["next_frozen_phi"] < 0.005
        assert abs(on[0]["next_frozen_phi"] - 2 / 3) < 0.005
        assert intersects(off[-1]["phi_interval"], on[-1]["phi_interval"])
