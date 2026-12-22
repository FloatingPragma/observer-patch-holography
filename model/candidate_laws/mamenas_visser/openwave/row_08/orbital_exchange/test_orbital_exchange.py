import math

import numpy as np
import pytest
from scipy.linalg import expm

from . import __main__ as experiment
from . import clocks
from .clocks import SHOTS, phase_interval, seam


def test_shelf_phase_is_checked_even_when_population_statistics_match():
    energy, _ = experiment.resonances(*seam()[:2])
    pulse, _ = experiment.changed_readings("flat", energy)
    columns = [experiment.INDEX[w] for w in ((1, 0, 4), (0, 1, 3))]
    changed = pulse.copy()
    changed[columns[0], :] *= -1
    np.testing.assert_array_equal(abs(changed)**2, abs(pulse)**2)
    with pytest.raises(AssertionError):
        clocks.verify_shelf_pulse(changed, columns)


def test_native_rung_conservation_checks_excited_branches(monkeypatch):
    basis, _ = clocks.source_frame()
    reordered = basis[:, [0, 2, 1, 3, 4, 5]]
    altered_turn = np.kron(reordered @ basis.conj().T, np.eye(6))
    branches = clocks.branches
    monkeypatch.setattr(clocks, "branches", lambda edge: [
        [altered_turn @ k for k in group] for group in branches(edge)])
    with pytest.raises(AssertionError):
        clocks.seam()


def test_complete_predictions_and_independent_local_counts():
    result = experiment.run(full=True)
    assert len(result["words"]) == result["input_words"] == 72
    assert result["high_to_low_at_fixed_words"] == 8
    assert result["high_to_low_at_fixed_counts"] == 16
    assert result["minimum_incident_marked_rungs"] == 1
    assert result["archived_clock_bounds"]["minimum_cold_detuning_lower_99"] > 0.1
    assert result["archived_clock_bounds"]["placement_intervals"] == 24
    assert result["archived_clock_bounds"]["orbital_intervals"] == [12, 12]
    assert result["archived_clock_bounds"]["matched_transfers_per_separate_booking"] == [SHOTS] * 8
    for name in ("bypass", "flat", "ladder"):
        bank = np.asarray(result[name])
        assert bank.shape == (72, 72)
        assert np.min(bank) >= 0
        np.testing.assert_allclose(bank.sum(axis=0), 1)
    assert np.shape(result["native_by_sign"]) == (2, 72, 72)
    assert result["largest_total_variation"] == pytest.approx(1)
    for word in result["maximizing_words"]:
        q = experiment.INDEX[word]
        assert result["flat"][q][q] == pytest.approx(0, abs=1e-14)
        assert result["ladder"][q][q] == pytest.approx(1)
    assert result["equal_probability_inputs"] == 60
    assert result["same_amplitude_dimension"] == 60
    assert [group["dimension"] for group in result["relative_phase_sectors"]] == [2, 4, 60, 4, 2]
    assert result["indistinguishable_hermitian_dimension"] == 3640
    assert len(result["maximizing_words"]) == 4


def test_source_and_register_ladder_derive_the_exchange_as_a_tensor_operator():
    lower = np.diag(np.sqrt([1., 2.]), 1)
    clear_raise, marked_lower = np.zeros((6, 6)), np.zeros((6, 6))
    clear_raise[:3, :3], marked_lower[3:, 3:] = lower.T, lower
    step = np.kron(clear_raise, marked_lower) + np.kron(marked_lower, clear_raise)
    down = np.array([[0, 1], [0, 0]])
    ordered = np.kron(down, step)
    np.testing.assert_allclose(experiment.exchange_generator("ladder"), ordered + ordered.T)
    # A passive entangled reference need not be measured in the energy audit.
    energy, _ = experiment.resonances(*seam()[:2])
    generator = ordered + ordered.T
    u = np.kron(expm(-.5j * math.pi * generator), np.eye(2))
    h = np.diag(np.repeat(energy, 2))
    np.testing.assert_allclose(h @ u, u @ h, atol=1e-13)
    with pytest.raises(ValueError):
        experiment.exchange_generator("missing")


def test_work_laws_preserve_a_ray_but_disagree_on_its_equal_energy_superposition():
    energy, _ = experiment.resonances(*seam()[:2])
    pulses = [experiment.changed_readings(name, energy)[0] for name in ("flat", "ladder")]
    p, q = (experiment.INDEX[w] for w in ((1, 1, 5), (0, 2, 4)))
    assert energy[p] == pytest.approx(energy[q])
    x, y = np.eye(len(energy))[[p, q]]
    for ray in ((x + y) / math.sqrt(2), (x - y) / math.sqrt(2)):
        left, right = (u @ ray for u in pulses)
        assert abs(np.vdot(left, right) - 1) > 1
        np.testing.assert_allclose(np.outer(left, left.conj()), np.outer(right, right.conj()), atol=1e-14)
    # x is the equal superposition of these two relative-phase eigenstates.
    # Its outgoing energy is common but the complete orbital records differ.
    left, right = (u @ x for u in pulses)
    assert abs(np.vdot(left, right)) < 1e-14


def test_balancing_mean_energy_can_conceal_cold_off_resonance_records():
    spacings, gap, _ = seam()
    b = spacings[1]
    # A changed operation can always release yet conserve only the mean on
    # this enrollment. The two terminal energy readings both miss the gap.
    p_two = (gap - b) / b
    assert 0 < p_two < 1
    energies = np.array([b, 2*b])
    probabilities = np.array([1 - p_two, p_two])
    assert np.dot(probabilities, energies) == pytest.approx(gap)
    distance = min(abs(energies - gap))
    conditional_defect = math.sqrt(np.dot(probabilities, (energies - gap)**2))
    assert distance > .12 and conditional_defect >= distance
    with pytest.raises(ArithmeticError, match="integer resonance"):
        experiment.resonances(spacings, b)


def test_leakage_bound_is_sharp_on_a_cold_near_resonance():
    spacings, gap, _ = seam()
    b = spacings[1]
    # Mix |high, marked ground> with |low, marked upper>. The second is the
    # nearest allowed cold return. Both records retain the same sector count.
    theta = .3
    u = np.array([[math.cos(theta), -math.sin(theta)], [math.sin(theta), math.cos(theta)]])
    h = np.diag([gap, 2 * b])
    defect = np.linalg.norm(h @ u - u @ h, ord=2)
    delta = experiment.run()["minimum_cold_detuning"]
    assert (defect / delta)**2 == pytest.approx(abs(u[1, 0])**2)


def test_phase_verifier_rejects_bad_counts_and_wrong_exposures():
    n = SHOTS
    bank = {"quadrature_hits": [n, n // 2]}
    lo, hi = phase_interval(bank, 0., 1.)
    assert lo < 0 < hi
    for gap, exposure in ((0., -1), (math.inf, 1.), (2 * math.pi, 1.)):
        with pytest.raises(ValueError):
            phase_interval(bank, gap, exposure)
    with pytest.raises(ValueError):
        phase_interval(bank, None, 1.)
    for hits in ((n,), (True, 1), (n+1, 0)):
        with pytest.raises(ValueError):
            phase_interval({"quadrature_hits": hits}, 0., 1.)


def test_distinct_orthogonal_outputs_can_give_identical_orbital_records():
    energy, matching = experiment.resonances(*seam()[:2])
    pulses = [experiment.changed_readings(name, energy)[0] for name in ("flat", "ladder")]
    p, q = (experiment.INDEX[w] for w in ((1, 1, 5), (0, 2, 4)))
    probe = np.zeros(72, dtype=complex)
    probe[p], probe[q] = 1 / math.sqrt(2), 1j / math.sqrt(2)
    left, right = (u @ probe for u in pulses)
    assert energy[p] == pytest.approx(energy[q])
    np.testing.assert_allclose(abs(left)**2, abs(right)**2, atol=1e-14)
    np.testing.assert_allclose(abs(right[[p, q]])**2, [.5, .5], atol=1e-14)
    assert abs(np.vdot(left, right)) < 1e-14

    # Basis-state preparation alone witnesses six independent record
    # differences. Each changed two-word block has only two complementary
    # outcomes, and its own distinct pair of terminal labels.
    population_derivatives = abs(pulses[0])**2 - abs(pulses[1])**2
    assert np.linalg.matrix_rank(population_derivatives, tol=1e-12) == 6
    fixed = [(w, v) for w, v in matching if w[1] // 3 == v[1] // 3]
    comparison = experiment.compare_channels(*pulses, fixed)
    assert comparison["rung_readout_difference_rank"] == 6
    assert comparison["rung_readout_equal_hermitian_dimension"] == 5178


@pytest.mark.parametrize(("damage", "message"), [
    ("missing_source_clock", "Missing or repeated source"),
    ("zero_herald", "double herald"),
    ("relabel_herald", "herald outcome"),
    ("zero_sign_partition", "denominator"),
    ("unbalanced_sign", "placement sign"),
    ("matched_switch", "expected mean work"),
    ("idle_detuned", "commissioned shelf pulse"),
    ("failed_cycle", "reverse shelf cycle"),
    ("native_shelf", "native-only"),
])
def test_acquisition_requires_the_named_preparations_and_work_controls(damage, message):
    import gzip
    import json
    from . import clocks

    data = json.loads(gzip.decompress(clocks.RECEIPT.read_bytes()))
    station = data["stations"][0]
    comparison = station["comparisons"][clocks.SOURCES[0]]
    herald = station["held_cold_heralds"][0]
    source_arm = comparison["native_placement"]["spectator_clear"]
    meters = comparison["work_meter"]
    if damage == "missing_source_clock":
        station["native_source_clocks"].pop()
    elif damage == "zero_herald":
        herald["hits"] = [SHOTS, 0, 0, 0]
    elif damage == "relabel_herald":
        herald["herald_order"].reverse()
    elif damage == "zero_sign_partition":
        source_arm["initial_sign_hits"] = [0, 0]
    elif damage == "unbalanced_sign":
        source_arm["initial_sign_hits"] = [SHOTS - 1, 1]
    elif damage == "matched_switch":
        meters["matched"]["legs"]["charge_out_work_in"]["switching_work"].update(hits=SHOTS, reading=math.pi/4)
    elif damage == "idle_detuned":
        leg = meters["upper_clear"]["legs"]["charge_out_work_in"]
        leg["joint_cold_slots_and_work_counts"] = [SHOTS, 0]
        leg["switching_work"].update(hits=SHOTS//2, reading=0.)
    elif damage == "failed_cycle":
        meters["matched"]["reverse_complete_cycle"] = [SHOTS-1, 1]
    elif damage == "native_shelf":
        station["native_only_charge_move_and_work_raise"] = [SHOTS//2-1, SHOTS//2, 1, 0]
    spacings, gap, _ = seam()
    with pytest.raises(ValueError, match=message):
        clocks.read_acquisition(data, spacings, gap)
