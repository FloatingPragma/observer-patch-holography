import numpy as np
import pytest

from . import work_register as meter
from . import placement_work as placement


def test_native_sign_is_lost_on_a_sharp_work_record():
    amplitudes, _ = meter.native_amplitudes()
    ops = meter.instrument(amplitudes, 1)
    for sign in range(2):
        state = np.array([1., (-1.)**sign]) / np.sqrt(2)
        native = abs(amplitudes @ state)**2
        np.testing.assert_allclose(native.sum(axis=1), np.eye(2)[sign], atol=1e-14)
        joint = meter.records(ops, np.kron(state, [0., 1., 0.]))
        np.testing.assert_allclose(joint.sum(axis=(1, 2)), [.5, .5, 0], atol=1e-14)
    # A bypass reads the incident order and leaves the sharp pointer at one.
    for order in range(2):
        state = np.kron(np.eye(2)[order], [0., 1., 0.])
        joint = meter.records(ops, state).sum(axis=0)
        expected = np.zeros((2, 3))
        expected[order, 1] = expected[1-order, 2*order] = .5
        np.testing.assert_allclose(joint, expected, atol=1e-14)
        assert abs(state.reshape(2, 3)[order, 1])**2 == 1


def test_pointer_price_matches_one_ended_clock_on_both_archived_sources():
    _, price = meter.native_amplitudes()
    evidence = placement.run()
    for station in evidence["stations"]:
        for source in station["sources"].values():
            intervals = source["intervals"]
            for name, predicted in (("spectator_clear", price), ("spectator_marked", price),
                                    ("return_held", -price), ("both_held", 0.)):
                for low, high in intervals[name]:
                    assert low <= predicted <= high


def test_visibility_with_independent_complex_pointer_and_conjugate_quadrature():
    amplitudes, _ = meter.native_amplitudes()
    width = 4
    pointer = np.array([0, .4j, -.1+.3j, .7, .2-.6j, 0], complex)
    pointer /= np.linalg.norm(pointer)
    # The two alternatives arrive at the same pointer level from adjacent starts.
    adjacent = np.vdot(pointer[1:], pointer[:-1])
    assert abs(adjacent.imag) > .05
    ops = meter.instrument(amplitudes, width)
    for phase in (1, -1, 1j, -1j):
        state = np.kron(np.array([1, phase]) / np.sqrt(2), pointer)
        signs = meter.records(ops, state).sum(axis=(1, 2))
        np.testing.assert_allclose(signs[0] - signs[1], (phase*adjacent).real, atol=1e-13)
    assert abs(adjacent) <= np.cos(np.pi / (width + 1))


def test_invariant_bound_for_mixed_pointers_and_all_energy_readers():
    rng = np.random.default_rng(8149)
    amplitudes, _ = meter.native_amplitudes()
    for width in range(1, 9):
        x = rng.normal(size=(width, 3)) + 1j*rng.normal(size=(width, 3))
        density = x @ x.conj().T
        density /= np.trace(density)
        # Delete precisely the entries inaccessible to a joint reader that
        # commutes with total energy. Helstrom's test on each block is optimal.
        delta = np.kron([[0, 1], [1, 0]], density)
        total = np.add.outer([0, 1], np.arange(width)).ravel()
        delta[total[:, None] != total[None, :]] = 0
        distance = abs(np.linalg.eigvalsh(delta)).sum() / 2
        assert meter.energy_invariant_distance(density) == pytest.approx(distance)
        assert distance <= np.cos(np.pi / (width + 1)) + 1e-14
        limits = meter.parity_readouts(amplitudes, density)
        assert limits["optimal_incoming_invariant"] == pytest.approx(distance)
        assert limits["fixed_sign_only"] <= limits["fixed_outgoing_invariant"] + 1e-14
        assert limits["fixed_outgoing_invariant"] <= distance + 1e-14
    with pytest.raises(ValueError):
        meter.energy_invariant_distance(np.diag([-.25, 1.25]))


def test_invariant_effects_before_and_after_the_fixed_pointer():
    cases = meter.run()["parity_readout_distances"]
    assert cases["relative_quarter_turn"] == pytest.approx({
        "optimal_incoming_invariant": .5, "fixed_outgoing_invariant": 0., "fixed_sign_only": 0.})
    assert cases["alternating_coherences"] == pytest.approx({
        "optimal_incoming_invariant": 2/3, "fixed_outgoing_invariant": 2/3, "fixed_sign_only": 0.})


def test_complete_work_register_and_invalid_amplitude_control():
    result = meter.run(full=True)
    phase = np.array(result["one_rung_complementary_phase_read"])
    np.testing.assert_allclose(phase.sum(axis=(1, 2)), [[1, 0, 0], [0, 1, 0]], atol=1e-14)
    for entry in result["comparisons"]:
        banks = entry["sign_or_refusal_output_order_final_pointer"]
        assert len(banks) == 10
        for data in banks.values():
            assert np.shape(data) == (3, 2, entry["pointer_levels"])
            assert np.min(data) >= 0
            np.testing.assert_allclose(np.sum(data), 1, atol=1e-14)
        width = entry["interior_rungs"]
        np.testing.assert_allclose(entry["minimum_sign_only_parity_error"],
                                   np.sin(np.pi / (2 * (width + 1)))**2, atol=1e-14)
    a, _ = meter.native_amplitudes()
    a[:, 0, 0] = 0
    with pytest.raises(AssertionError):
        meter.instrument(a, 2)
