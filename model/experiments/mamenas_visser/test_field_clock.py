import numpy as np
import pytest

from model.experiments.seam_program.clocked_field import scalar_kernel, stopping_law

from .field_clock import run


@pytest.fixture(scope="module")
def experiment():
    return run()


def test_compiled_field_distinguishes_synchronized_and_ungated_service(experiment):
    material = experiment["compiled_cell_experiment"]
    shots = experiment["field_shots"]
    allowance = np.sqrt(np.log(2 * 3 * 3 * 10 * 2 / .01) / (2 * shots))
    for row in material["stopping_reads"]:
        ticks = row["accepted_counter"]
        assert abs(row["phase_ticks"] - ticks) < .005
        stopping = np.array(row["field_opportunities_probability"])
        periods = np.arange(len(stopping))
        passed = stopping.sum()
        np.testing.assert_array_equal(stopping, stopping_law(ticks, len(stopping) - 1)[0])
        assert row["synchronized_periods_if_stopped"] == 2 * ticks
        for order, every, gated in zip(material["private_orders"], row["every_opportunity_counts"],
                                        row["on_accepted_counts"], strict=True):
            matches = np.array([
                abs(scalar_kernel(material["shape"], order, site, periods))**2
                for site in material["matched_sites_then_unmatched_and_timeout"]
            ])
            forecast_every = matches @ stopping
            forecast_gated = matches[:, 2 * ticks] * passed
            for observed, forecast in ((every, forecast_every), (gated, forecast_gated)):
                complete = np.r_[forecast, passed - forecast.sum(), 1 - passed]
                assert sum(observed) == shots
                assert np.max(abs(np.array(observed) / shots - complete)) < allowance
    assert material["stopping_reads"][-1]["largest_probability_shift"] > .4


def test_phase_timed_field_refines_to_the_same_continuum(experiment):
    shots = experiment["field_shots"]
    read_allowance = np.sqrt(np.log(2 * 4 * 3 / .01) / (2 * shots))
    previous = None
    for row in experiment["analytic_refinements"]:
        low, high = row["chart_time_interval"]
        assert low <= 1 <= high
        assert row["phase_radians_per_tick"] == pytest.approx(2 / row["size"], abs=1e-13)
        errors = []
        for mode in row["mode_reads"]:
            assert mode["synchronized_error"] <= mode["discrete_spatial_allowance"]
            assert mode["synchronized_error"] < mode["every_opportunity_error"]
            actual = mode["synchronized_detector"]["yes"] / shots
            forecast = mode["continuum_from_phase_read"]
            budget = mode["phase_read_probability_allowance"] + mode["discrete_spatial_allowance"]
            assert abs(actual - forecast) <= budget + read_allowance
            errors.append(mode["synchronized_error"])
        if previous is not None:
            assert 3.8 < previous / max(errors) < 4.2
        previous = max(errors)
