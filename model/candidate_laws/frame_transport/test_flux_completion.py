import numpy as np
import pytest

from . import flux_completion as completion, law


def test_full_reference_and_native_source_map():
    result = completion.run()
    assert result['fixed_chart_register_period'] == 240
    assert result['independent_mouth_periods'] == [240] * law.PORTS
    assert result['compensated_charged_seam_operators_compared'] == 720
    assert result['registered_crossing_lift'] == {
        'native_write_branches': 18, 'memory_and_port_basis_dimension': 99,
        'signed_exports_in_complete_basis': {'echo': [-1, 0, 1], 'free_seam_at_quarter_exposure': [-2, -1, 0, 1, 2]},
    }


def test_compact_counter_treats_face_and_fixed_chart_periods_differently():
    counts = np.ones(12, dtype=int)
    zeros = [0] * 12
    baseline = completion.completed_links(counts, zeros)
    curl, _ = completion.face_incidence()

    def displaced(amount):
        memory = [0] * 12
        memory[3] = amount
        return completion.completed_links(counts, memory)

    # A displacement of 12 makes the total legal but changes charged
    # face holonomies. A displacement of 60 is locally pure gauge.
    for amount, same_faces in ((12, False), (60, True)):
        delta = displaced(amount) - baseline
        face_turns = np.asarray(curl, dtype=int) @ [delta[a, b] / 60 for a, b in law.CELL_SEAMS]
        for species in law.FRAMED:
            actual = np.exp(2j * np.pi * species.load * face_turns)
            assert np.allclose(actual, 1, atol=1e-12) == same_faces
        assert not np.allclose(np.exp(2j * np.pi * delta / 60), 1)
    np.testing.assert_array_equal(displaced(240 * 10**80), baseline)
    np.testing.assert_array_equal(displaced(-240 * 10**80), baseline)


def test_cyclic_lift_preserves_interference_from_two_counter_branches():
    # The two inputs have the same left load plus export modulo 240.
    # A Hadamard on the exchange subspace interferes them into one output.
    h = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    state = {239: np.array([0, 1]) / np.sqrt(2), 0: np.array([1, 0]) / np.sqrt(2)}
    result = completion.lifted_seam_action(h, state, (0, 1))
    np.testing.assert_allclose(result[0], [1, 0], atol=1e-15)
    np.testing.assert_allclose(result[239], [0, 0], atol=1e-15)
    # If the two contributing histories were read irreversibly, the first
    # outcome would have probability one half.
    incoherent = sum(np.linalg.norm(completion.lifted_seam_action(h, {j: v}, (0, 1))[0]) ** 2
                     for j, v in state.items())
    assert incoherent == pytest.approx(0.5)


def test_uniform_comparison_has_no_memory_and_uses_its_declared_tie_rule():
    x = np.array([1] * 6 + [0] * 6)
    for species in law.FRAMED:
        np.testing.assert_allclose(completion.uniform_cost(species, x), law.framed_cell_cost(species, x + 0.5))
        assert not np.allclose(completion.uniform_cost(species, x), law.framed_cell_cost(species, x - 0.5))


@pytest.mark.parametrize('bad', [1., False, np.bool_(True), None])
def test_registered_loads_and_pointer_records_require_exact_integers(bad):
    with pytest.raises(ValueError):
        completion.completed_cost(law.A, [bad, *([1] * 11)], [0] * 12)
    with pytest.raises(ValueError):
        completion.record_transfer(bad, 0)


def test_invalid_flux_preparation_and_nonseam_are_rejected():
    with pytest.raises(ValueError, match='divisible'):
        completion.completed_links([0] * 11 + [1], [0] * 12)
    with pytest.raises(ValueError, match='internal'):
        completion.completed_seam(law.A, 0, 0, [1] * 12, [0] * 12, 'write')
