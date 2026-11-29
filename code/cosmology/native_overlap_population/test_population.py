"""Controls for native conversion and for the complete joint-record decoder."""

from fractions import Fraction
import json

import numpy as np

from . import measure, modular_forecast as modular


def test_native_echo_conversion_uses_full_source_space():
    u, free, c, d = measure.operators()
    z = c + d
    np.testing.assert_allclose(z[:, None] * u, u * z[None, :], atol=3e-14)
    blank = np.eye(99)[:, measure.law.SRC.index((2, 0))]
    written = u @ blank
    assert abs(abs(written) ** 2 @ c - 1) < 3e-14
    assert abs(abs(written) ** 2 @ d) < 3e-14
    assert abs(abs(free @ blank) ** 2 @ c) < 3e-14
    np.testing.assert_allclose(u @ written, blank, atol=3e-14)


def test_a_qnd_census_changes_a_future_coherent_write():
    result = measure.census_control(*measure.operators())
    assert abs(result["two_half_echoes_unread_head_probability"] - 1) < 3e-14
    assert (
        abs(result["two_half_echoes_with_intermediate_complete_census"] - 0.5) < 3e-14
    )
    assert abs(result["half_echo_no_write_probability"] - 0.5) < 3e-14


def test_boundary_records_resolve_equal_ordinary_snapshots():
    u, free, c, d = measure.operators()
    board = measure.federation(0)
    path, distances = measure.path_to_remote(board)
    outward = measure.genealogy(board, path, distances, "double_outward", u, free, c, d)
    inward = measure.genealogy(board, path, distances, "vacancy_inward", u, free, c, d)
    assert outward["initial_load_word"] == inward["initial_load_word"]
    assert outward["final_load_word"] == inward["final_load_word"]
    assert outward["held_head_census"] != inward["held_head_census"]
    without_flux = (
        np.array(outward["ordinary_initial_double_census"])
        - outward["ordinary_final_double_census"]
    )
    assert np.max(abs(without_flux - outward["held_head_census"])) > 0.9


def test_joint_native_tomography_retains_phase_information():
    bell_plus = np.array([1, 0, 0, 1]) / np.sqrt(2)
    bell_minus = np.array([1, 0, 0, -1]) / np.sqrt(2)
    rho_plus = np.outer(bell_plus, bell_plus)
    rho_minus = np.outer(bell_minus, bell_minus)
    for q in (-1, 1):
        _, response = modular.calibration(q)
        plus = modular.decode(modular.record_tables(rho_plus, q), response)
        minus = modular.decode(modular.record_tables(rho_minus, q), response)
        np.testing.assert_allclose(plus, rho_plus, atol=2e-13)
        np.testing.assert_allclose(minus, rho_minus, atol=2e-13)
        np.testing.assert_allclose(
            np.trace(plus.reshape(2, 2, 2, 2), axis1=1, axis2=3),
            np.trace(minus.reshape(2, 2, 2, 2), axis1=1, axis2=3),
            atol=2e-13,
        )
        assert abs(np.trace(modular.PAULI[5] @ (plus - minus))) > 1.99


def test_same_parity_and_marginals_do_not_predict_modular_charge():
    x = modular.preparations()["equilibrium"]
    replacement = modular.marginal_replacement(x)
    for block, independent in zip(x, replacement, strict=True):
        np.testing.assert_allclose(
            np.trace(block.reshape(2, 2, 2, 2), axis1=1, axis2=3),
            np.trace(independent.reshape(2, 2, 2, 2), axis1=1, axis2=3),
            atol=2e-13,
        )
        np.testing.assert_allclose(
            np.trace(block.reshape(2, 2, 2, 2), axis1=0, axis2=2),
            np.trace(independent.reshape(2, 2, 2, 2), axis1=0, axis2=2),
            atol=2e-13,
        )
    eigen, axes = np.linalg.eigh(x)
    k = (axes * (-np.log(eigen))[:, None, :]) @ axes.conj().transpose(0, 2, 1)
    contrast = float(np.einsum("bij,bji->", k, replacement - x).real)
    assert contrast > 0.23


def test_direct_counter_forecast_includes_every_quiet_tag():
    receipt = json.loads((modular.HERE / "modular_results.json").read_text())
    for q in ("-1", "1"):
        for stocks in receipt["forecasts"][q].values():
            for groups in stocks.values():
                assert (
                    abs(sum(g["complete_tag_probability"] for g in groups.values()) - 1)
                    < 3e-11
                )
                for group in groups.values():
                    assert (
                        abs(
                            group["direct_public_counter_forecast_nats"]
                            - group["terminal_native_tomography_K_reading_nats"]
                        )
                        < 3e-11
                    )
    assert receipt["kernel_only_K_reading_error_bound_nats"] < 1e-7


def test_energy_population_bound_is_a_tight_conditional_assignment():
    assert measure.CAP == Fraction(11, 32)
    assert Fraction(33, 1) / (2 * 48) == measure.CAP
    assert Fraction(48, 33) * Fraction(639, 500) - Fraction(1, 2) == Fraction(
        3737, 2750
    )


def test_actual_entropy_first_law_uses_the_evolved_reference():
    receipt = json.loads((modular.HERE / "modular_results.json").read_text())
    records = receipt["evolved_reference_first_law"]["records"]
    for q in ("-1", "1"):
        for appointment in ("0", "2", "4"):
            for view in ("heads_only", "joint_three_tag_heads"):
                row = records[q][appointment]["views"][view]
                assert (
                    row["smallest_positive_reference_eigenvalue"]
                    > row["propagation_reference_operator_error_bound"]
                )
                for direction in row["source_directions"].values():
                    target = direction["output_reference_entropy_slope"]
                    for experiment in direction["finite_comparisons"]:
                        assert abs(experiment["central_entropy_slope"] - target) <= (
                            experiment["central_difference_analytic_error_bound"]
                            + experiment["numerical_slope_allowance"]
                        )
                        for finite in experiment["finite_entropy_identities"]:
                            assert (
                                abs(
                                    finite["entropy_delta"]
                                    - finite["modular_delta_at_output_reference"]
                                    + finite["relative_entropy"]
                                )
                                < 3e-12
                            )
    # These are source-register entropy slopes, without an output-volume claim.
    vacancy = records["-1"]["4"]["views"]["heads_only"]["source_directions"]["pairing"]
    excess = records["1"]["4"]["views"]["heads_only"]["source_directions"]["pairing"]
    assert (
        vacancy["output_reference_entropy_slope"]
        > vacancy["propagation_and_reference_log_error_bound_nats"]
    )
    assert (
        excess["output_reference_entropy_slope"]
        < -excess["propagation_and_reference_log_error_bound_nats"]
    )
