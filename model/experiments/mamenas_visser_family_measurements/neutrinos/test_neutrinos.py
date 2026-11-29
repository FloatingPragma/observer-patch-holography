import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser.__main__ import rank_one
from model.experiments.mamenas_visser_family_measurements.neutrinos import (
    __main__ as experiment,
)


def test_chart_and_native_source_tag_blindness():
    graph = cell()
    ds = shortest_path(graph.adjacency(), unweighted=True)
    assert list(ds[experiment.PATH[0], list(experiment.PATH)]) == [0, 1, 2, 3]
    _, operators = experiment.bookings(np.random.default_rng(8631), True)
    basis = experiment.tag_basis()
    for frame in (basis, basis.conj()):
        for launch in frame.T:
            density = rank_one(launch)
            assert np.isclose(law.mismatch(density, experiment.HOST), 2 / 3)
            readouts = experiment.flight(operators, launch, "native", 1)
            for _, far in readouts:
                np.testing.assert_allclose(far, np.eye(3) / 3, atol=2e-13)
            # A source measurement in its original basis detects the local rotation.
            assert abs(np.vdot(launch, readouts[0][0] @ launch).real - 1) > 1e-4


def test_actual_joint_swap_and_mass_offset():
    _, ops = experiment.bookings(np.random.default_rng(16743), True)
    basis = experiment.tag_basis()
    for frame in (basis, basis.conj()):
        for j in range(3):
            launch = frame[:, j]
            joint = np.kron(rank_one(launch), experiment.HOST)
            exchanged = law.exchange_control(ops[0], joint, weight=1)
            remote = law.marginals(exchanged)[1][:3, :3]
            turn = ops[0][0][:3, :3]
            native_frame = turn.conj().T @ remote @ turn
            received = experiment.flight(ops, launch, "swap", 1)[0][1]
            np.testing.assert_allclose(received, native_frame, atol=2e-13, rtol=0)
            for energy in experiment.ENERGY:
                original = experiment.flight(ops, launch, "swap_phase", energy)
                shifted = experiment.flight(
                    ops, launch, "swap_phase", energy, experiment.DIALS + 4.0
                )
                for length, ((_, rho), (_, same)) in enumerate(
                    zip(original, shifted, strict=True), start=1
                ):
                    expected = experiment.expected_tags(
                        frame, j, length, energy, experiment.DIALS
                    )
                    np.testing.assert_allclose(
                        np.diag(frame.conj().T @ rho @ frame),
                        expected,
                        atol=2e-13,
                        rtol=0,
                    )
                    np.testing.assert_allclose(rho, same, atol=2e-13, rtol=0)


def test_counts_and_mass_inference_from_recorded_histories():
    record = json.loads(experiment.RECEIPT.read_text())
    assert len(record["tag_code_key_after_readout"]) == 6
    assert record["statistical_family"]["actual_number_of_bounds"] <= 2048
    for lab in record["labs"]:
        assert sum(lab["public_opportunities"]) == 3
        for population in (lab["source_booking"], lab["blank_booking"]):
            for r in population:
                a, b, c = r["swap_yes_aa_bb_ab"]
                assert (
                    abs(r["raw_phi"] - 2 * (a + b - 2 * c) / experiment.BOOKING_SHOTS)
                    < 1e-9
                )
        for datum in lab["effort"]:
            assert datum["interval"][0] < 2 / 3 < datum["interval"][1]
        for site, gap in enumerate(experiment.DIALS[1:]):
            for arm, comparand in (("swap", 0.0), ("swap_phase", gap)):
                row = lab["ramsey_at_first_receiver"][arm][site]
                means = [(c[0] - c[1]) / sum(c) for c in row["signed_counts_X_Y"]]
                np.testing.assert_allclose(
                    2 * np.arctan2(means[1], means[0]), row["splitting_fit"], atol=1e-9
                )
                assert (
                    row["splitting_interval"][0]
                    < comparand
                    < row["splitting_interval"][1]
                )
            native = lab["ramsey_at_first_receiver"]["native"][site]
            assert native["splitting_fit"] is None
            assert native["visibility_upper"] < 0.01
        for item in lab["terminal_banks"]:
            for channel in item["energy_runs"]:
                for counts in channel["receiver_counts_by_arm"].values():
                    assert all(sum(h) == experiment.SHOTS for h in counts)
        assert lab["summary"]["largest_native_deviation_upper"] < 0.005
        assert lab["summary"]["largest_routed_tag_error_from_ramsey_only_fit"] < 0.003
        assert lab["summary"]["largest_conjugate_tag_difference_at_3_over_1"] > 0.3
