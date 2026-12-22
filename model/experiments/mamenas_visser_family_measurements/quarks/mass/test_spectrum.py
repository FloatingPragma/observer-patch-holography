import json
from itertools import product

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from model.experiments.replay_comparison import check_replay

from . import __main__ as m


def test_complete_work_and_colour_instrument_in_native_local_frames():
    """Check the two-level reduction on 2 x 3 x 3, for each private source tag."""
    turns = m.local_frames((1, 0), [{"phi_estimate": 0.66}, {"phi_estimate": 0.68}])
    gate = np.kron(*turns)
    both = block_diag(gate, gate)
    terminal = np.linalg.matrix_power(gate, m.TICKS)
    eyes = np.eye(9)
    for tuning, gap, g in [(18, 18, m.COUPLING), (17, 18, m.COUPLING), (18, 18, 0)]:
        bare = block_diag(tuning * eyes, gap * m.TRACE_DENSITY)
        singlet = np.r_[np.zeros(9), m.TRACE]
        probabilities = np.zeros((4, 4))
        for vacuum in m.VACUA:
            start = np.r_[vacuum, np.zeros(9)]
            forward = np.outer(singlet, start.conj())
            interaction = g * (forward + forward.conj().T)
            commutator = np.linalg.norm(bare @ interaction - interaction @ bare)
            if tuning == gap or g == 0:
                assert commutator < 1e-12
            else:
                assert commutator > 0.1
            pulse = expm(-1j * (bare + interaction))
            state = start
            for step in range(m.TICKS):
                frame = np.linalg.matrix_power(both, step)
                state = both @ frame @ pulse @ frame.conj().T @ state
            charged, spent = state[:9], state[9:]
            for k, basis in enumerate(m.AXES):
                equal = terminal @ np.column_stack(
                    [np.kron(v, v.conj()) for v in basis.T]
                )
                hits = [
                    float(np.linalg.norm(equal.conj().T @ v) ** 2)
                    for v in (charged, spent)
                ]
                weights = [float(np.vdot(v, v).real) for v in (charged, spent)]
                probabilities[k] += (
                    np.array(
                        [weights[0] - hits[0], hits[0], weights[1] - hits[1], hits[1]]
                    )
                    / 3
                )
        transfer = m.work_transfer(tuning, gap) if g else 0
        read = m.colour_readers(turns, m.AXES)
        expected = np.column_stack(
            (
                (1 - transfer) * (1 - read[:, 0]),
                (1 - transfer) * read[:, 0],
                transfer * (1 - read[:, 1]),
                transfer * read[:, 1],
            )
        )
        np.testing.assert_allclose(probabilities, expected, atol=3e-13, rtol=0)


def test_grid_resolution_and_rank_with_hidden_offsets():
    for gap, tuning in product(m.GRID, repeat=2):
        splitting = np.hypot(tuning - gap, 2 * m.COUPLING)
        predicted = (2 * m.COUPLING * np.sin(m.TICKS * splitting / 2) / splitting) ** 2
        assert m.work_transfer(tuning, gap) == pytest.approx(predicted, abs=1e-12)
        if tuning == gap:
            assert predicted > 0.50
        else:
            assert predicted < 0.094
    d = m.energy_design()
    np.testing.assert_array_equal(d @ np.r_[np.ones(6), -np.ones(6)], np.zeros(36))
    training = [i * 6 + j for i, j in product(range(6), repeat=2) if i == 0 or j == 0]
    assert np.linalg.matrix_rank(d[training]) == np.linalg.matrix_rank(d) == 11
    arbitrary = np.linspace(-2, 3, 12)
    contact = np.linspace(-1, 1, 36)
    costs = np.array(m.SOURCE_COSTS).ravel()
    np.testing.assert_allclose(
        d @ (costs + arbitrary) + (contact - d @ arbitrary),
        d @ costs + contact,
        atol=1e-13,
        rtol=0,
    )


def test_native_rotations_and_complex_colour_frame_change():
    for start in (0, 3):
        b = slice(start, start + 3)
        generators = []
        for edge in m.law.LABELLING:
            gamma, delta = m.law.cell_seam_terms(edge)
            for x in (gamma[b, b], 1j * delta[b, b]):
                np.testing.assert_allclose(x.imag, 0, atol=1e-14)
                np.testing.assert_allclose(x + x.T, 0, atol=1e-14)
            generators.append(gamma[b, b].real.ravel())
        assert np.linalg.matrix_rank(generators) == 3
    plate = np.diag(np.exp(1j * np.array([0.8, -0.8, 0])))
    np.testing.assert_allclose(np.linalg.det(plate), 1)
    np.testing.assert_allclose(np.kron(plate, plate.conj()) @ m.TRACE, m.TRACE)
    assert abs(np.vdot(m.TRACE, np.kron(plate, plate) @ m.TRACE)) ** 2 < 0.11


def test_count_only_decoding_controls_and_held_conjugate_lines():
    doc = json.loads((m.HERE / "results.json").read_text())
    for lab in doc["labs"]:
        additive = lab["additive"]
        for bank in [
            *additive.values(),
            *lab["native_without_work_coupling"].values(),
            lab["opposite_offset_control"],
            lab["contact_control"],
            lab["dephased_after_transfer"],
        ]:
            check_replay(m.decode(bank["bins"]), bank["readout"])
        training = {
            k: bank["readout"]["joint_colour_lines"][0]
            for k, bank in additive.items()
            if k[0] == "A" or k[1] == "A"
        }
        assert len(training) == 11
        fit = m.recover(training)
        assert fit == lab["blind_fit"]
        assert len(fit["predicted_held"]) == 25
        for k, predicted in fit["predicted_held"].items():
            assert additive[k]["readout"]["joint_colour_lines"] == [predicted]
        ce = fit["predicted_held"]["CE"]
        assert lab["opposite_offset_control"]["readout"]["joint_colour_lines"] == [ce]
        assert lab["contact_control"]["readout"]["joint_colour_lines"] == [ce + 3]
        mixed = lab["dephased_after_transfer"]["readout"]
        assert mixed["meter_lines"] == [ce] and mixed["joint_colour_lines"] == []
        lo, hi = mixed["conditional_colour_fidelity_interval"]
        assert lo < 1 / 3 < hi
        for bank in lab["native_without_work_coupling"].values():
            assert bank["readout"]["maximum_joint_upper"] < 0.0005
            assert not np.any(np.asarray(bank["bins"])[:, :, 2:])
        ref = lab["unit_meter_reference"]
        assert ref["interval"][0] < 1 < ref["interval"][1]
        assert (
            lab["rephased_native_branches"]["maximum_branch_difference_rounded_up"]
            <= 1e-15
        )
        mirror = m.compare_conjugate_lines(additive)
        assert mirror == lab["putative_conjugate_line_comparison"]
        assert mirror["direct_grid_lines"] == [8, 12]
        assert mirror["sector_preserving_pairings"] == 36
        assert mirror["minimum_over_pairings_of_maximum_grid_mismatch"] == 4
        assert mirror["simultaneous_lower_bound_on_that_minimax"] > 3.3
        ratio = m.held_line_ratio(additive, fit)
        assert ratio == lab["held_line_ratio"]
        assert ratio["grid_ratio"] == ratio["prediction_from_training"] == 3
        assert ratio["continuous_interval"][0] < 3 < ratio["continuous_interval"][1]
