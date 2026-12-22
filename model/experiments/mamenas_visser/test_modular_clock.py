import numpy as np
import pytest

from .modular_clock import run


@pytest.fixture(scope="module")
def experiment():
    return run()


def test_independent_population_reads_predict_held_clock_phase(experiment):
    lo, hi = experiment["modular_time_interval_joint_99pct"]
    step = experiment["native_phase_per_accepted_tick"]["interval_echo"]
    assert lo < step / np.log(5) < hi
    shots = experiment["detector_shots"]
    error = np.sqrt(np.log(2 * 2 * 2 / .01) / (2 * shots))

    for row in experiment["held"]:
        native = np.array([x["yes"] / shots for x in row["native"]["mamenas_visser"]])
        predicted = row["mamenas_visser_modular_prediction"]
        assert np.max(abs(native - predicted)) < error + row["probability_allowance_from_reference"]
        for key in ("tracial_mamenas_visser_reference", "same_five_to_one_mamenas_visser_reference"):
            control = np.array([x["yes"] / shots for x in row[key]])
            assert np.max(abs(native - control)) > .2


def test_same_marginal_references_can_have_distinct_joint_modular_reads(experiment):
    product = np.array(experiment["product_reference_in_joint_energy_basis"])
    correlated = np.array(experiment["correlated_reference_with_same_marginals"])
    assert correlated.min() > 0
    for axis in (0, 1):
        np.testing.assert_allclose(correlated.sum(axis=axis), product.sum(axis=axis), atol=1e-14)
    first_hold = experiment["held"][0]["correlated_reference_by_interval_echo_eigenmode"]
    assert abs(first_hold[0][0]["yes"] - first_hold[1][0]["yes"]) > .3 * experiment["detector_shots"]
