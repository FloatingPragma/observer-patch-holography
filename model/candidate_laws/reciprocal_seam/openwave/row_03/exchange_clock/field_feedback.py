"""Compare field-to-phase responses on the receiver-tagged Level 202 stock."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.experiments.joined_seam.replay import VACANT, WEAK_DOWN, WEAK_UP
from ...row_02.defect_comparison.electron_decision.identity import read_preparations
from ..local_clock_fringe.carried_hand import PAULI
from ..local_clock_fringe.observer_readout import decode_clock, sample_clock
from .interference import H
from .lepton_candidate import FOOTPRINT, OUT as LEPTON, PARTNER, RECEIVER, SOURCE, load_receipts

OUT = Path(__file__).with_name("field-feedback-readout.json")
FACE = (0, 1, 5)
EDGES = ((0, 1), (1, 5), (5, 0))
SHOTS = 1 << 20
EPSILON = sqrt(log(2 * 512 / .005) / (2 * SHOTS))
PHASE_ERROR = 2 * asin(2 * sqrt(2) * EPSILON)


def prepared_field(circulation, label):
    q = CHARGE_THIRDS[label]
    readings = {e: Fraction(3 * circulation) for e in EDGES}
    readings[5, 0] -= q
    field = ElectricField(EDGES, readings, faces=(FACE,))
    assert dict(field.divergence()) == {0: q, 1: 0, 5: -q}
    return field


def crossing(field, left, right):
    term = swap_term(left, right, field.read(0, 1))
    assert term.amplitude == 1
    field.apply_term(0, 1, term)
    return term.left, term.right


def spectrum_from_records(readings, label, initial_h):
    """Frozen-face energy comparison in declared common energy units."""
    before = prepared_field(readings, label)
    after = prepared_field(readings, label)
    assert crossing(after, label, VACANT) == (VACANT, label)
    both = [tuple(f.read(*edge) for edge in EDGES) for f in (before, after)]
    energies = [sum((e / 3)**2 for e in row) / 2 for row in both]
    detuning = energies[1] - energies[0]
    q = -Fraction(CHARGE_THIRDS[label], 3)
    assert detuning == q * readings + q**2 / 2
    native = np.array(initial_h, complex)
    generator = native + np.diag(np.array(energies, dtype=float))
    values, vectors = eigh(generator)
    rate = float(values[1] - values[0])
    np.testing.assert_allclose(rate, sqrt(1 + detuning**2), atol=3e-14, rtol=0)
    return both, energies, detuning, generator, rate, vectors


def phase_read(rng, states, meters, exposures, clock, clock_error, rate):
    values = np.array([[np.vdot(state, op @ state).real for op in meters] for state in states])
    counts = rng.binomial(SHOTS, np.clip((1 + values) / 2, 0, 1))
    readings = 2 * counts / SHOTS - 1
    exact_complex = values[:, 0] + 1j * values[:, 1]
    np.testing.assert_allclose(exact_complex, np.exp(1j * rate * exposures),
                               atol=3e-13, rtol=0)
    assert np.max(abs(readings - values)) < 2 * EPSILON
    # The cadence and half-turn error rule certify the lift. Only the
    # observed counts and observed clock readings enter the rate fit.
    assert abs(rate) * (max(np.diff(clock)) + 2 * clock_error) + PHASE_ERROR < pi
    angles = np.unwrap(np.angle(readings[:, 0] + 1j * readings[:, 1]))
    angles -= angles[0]
    measured = angles[-1] / clock[-1]
    allowance = (PHASE_ERROR + abs(measured) * clock_error) / (clock[-1] - clock_error)
    assert abs(rate - measured) <= allowance
    assert np.max(abs(angles[1:-1] - measured * clock[1:-1])) <= 2 * PHASE_ERROR + 3 * clock_error
    return {"x_y_plus_counts": counts.tolist(), "decoded_final_angle": float(angles[-1]),
            "measured_signed_phase_rate": float(measured),
            "rate_99pct_interval": [float(measured - allowance), float(measured + allowance)]}


def early_late_replay(circulation, label, *, field_moves, slots=4):
    snapshots = []
    initial = prepared_field(circulation, label)
    # Book the exact same full crossing, once at each end of the run.
    # A quiet return preserves both labels and the field value it reads.
    for where in (0, slots - 1):
        field = prepared_field(circulation, label)
        left, right = label, VACANT
        for slot in range(slots):
            if slot == where:
                left, right = crossing(field, left, right)
            else:
                term, = repair_terms(left, right, field.read(0, 1))
                assert (term.left, term.right, term.flux, term.amplitude) == (
                    left, right, field.read(0, 1), 1)
            if field_moves:
                field.step()
        assert (left, right) == (VACANT, label)
        assert dict(field.divergence()) == {0: 0, 1: CHARGE_THIRDS[label], 5: -CHARGE_THIRDS[label]}
        end = [field.read(*e) for e in EDGES]
        assert [field.read(b, a) for a, b in EDGES] == [-e for e in end]
        snapshots.append(end)
    delta = [b - a for a, b in zip(*snapshots, strict=True)]
    if not field_moves:
        assert not any(delta)
        assert snapshots[0][0] - initial.read(0, 1) == -CHARGE_THIRDS[label]
    return {"early_final_flux_by_edge": list(map(str, snapshots[0])),
            "late_final_flux_by_edge": list(map(str, snapshots[1])),
            "late_minus_early": list(map(str, delta))}


def equilibrium_control():
    # Curl-free minimizers at the two positions. The same compensator
    # remains at port 5. Compare these independently prepared fields.
    home = (Fraction(-1, 3), Fraction(-1, 3), Fraction(2, 3))
    peer = (Fraction(1, 3), Fraction(-2, 3), Fraction(1, 3))
    energies = []
    for readings, expected in ((home, {0: -3, 1: 0, 5: 3}), (peer, {0: 0, 1: -3, 5: 3})):
        assert sum(readings) == 0
        field = ElectricField(EDGES, {e: 3 * f for e, f in zip(EDGES, readings)}, faces=(FACE,))
        assert dict(field.divergence()) == expected
        assert tuple(field.read(*e) / 3 for e in EDGES) == readings
        field.step()
        assert tuple(field.read(*e) / 3 for e in EDGES) == readings
        energies.append(str(sum(f**2 for f in readings) / 2))
    assert energies == ["1/3", "1/3"]
    return {"energy_at_either_port": energies, "electric_field_at_home_then_peer": [
        list(map(str, home)), list(map(str, peer))]}


def run(ldc, material, cache):
    raw = LEPTON.read_bytes()
    witnessed = json.loads(raw)
    assert witnessed["lower_receipt_at"] == [RECEIVER, 1] and witnessed["fixture"] == FOOTPRINT
    release, _, _, internal, custody, digests = load_receipts(ldc)
    assert digests == witnessed["collider_input_digests"]
    assert release["pulse_and_pointer"] == [RECEIVER, 1]
    assert custody == witnessed["one_seam_after_tagged_delivery"]["route"]
    assert custody["path"][-1] == [1431127699, 0]
    seams = {frozenset(e) for e in internal}
    assert all(frozenset(e) in seams for e in EDGES)
    if material:
        named, _, _ = read_preparations(cache or material, material)
        assert named == (SOURCE, PARTNER, RECEIVER)

    rng = np.random.default_rng(2026120391)
    times = np.arange(17) / 4
    stamps = sample_clock(rng, times)
    elapsed, radius = decode_clock(stamps)
    np.testing.assert_allclose(elapsed[:, 0], elapsed[:, 1], atol=radius.sum(), rtol=0)
    clock = elapsed[:, 1]
    plus = np.ones(2) / sqrt(2)
    arms = {}
    for label, code, circulation in (("lower_neg", WEAK_DOWN, -1), ("lower_zero", WEAK_DOWN, 0),
                                    ("lower_pos", WEAK_DOWN, 1), ("neutral_control", WEAK_UP, 1)):
        q = Fraction(CHARGE_THIRDS[code], 3)
        # Lean field convention is opposite to the stored outward reading
        # on this oriented seam. The late arm receives exp(i q h E).
        reference_rate = float(q * (-circulation))
        clocked = np.exp(1j * np.outer(times, np.array([0., reference_rate]))) * plus
        native = np.broadcast_to(plus, clocked.shape)
        # Each delay actually executes one complete identical booked
        # crossing and waits on the two sides; match final link records.
        for n in range(len(times)):
            fixed_field = early_late_replay(circulation, code, field_moves=False, slots=n + 1)
        moving_field = early_late_replay(circulation, code, field_moves=True)
        expected = str(Fraction(-128, 243) * CHARGE_THIRDS[code])
        assert moving_field["late_minus_early"] == [expected] * 3

        fluxes, energies, detuning, generator, gap, vectors = spectrum_from_records(circulation, code, H)
        initial = vectors @ plus
        states = np.array([expm(-1j * t * generator) @ initial for t in times])
        meters = [vectors @ op @ vectors.T.conj() for op in (PAULI[0], -PAULI[1])]
        # Dwell a stock launched at the source as a separate terminal
        # position record. This check uses no eigenmode-selective launch.
        position = np.array([abs(expm(-1j * t * generator)[0, 0])**2 for t in times])
        expected_pos = 1 - np.sin(times * gap / 2)**2 / gap**2
        np.testing.assert_allclose(position, expected_pos, atol=3e-14, rtol=0)
        position_counts = rng.binomial(SHOTS, position.clip(0, 1))
        assert np.max(abs(position_counts / SHOTS - position)) < EPSILON

        arms[label] = {"charge_thirds": CHARGE_THIRDS[code], "initial_oriented_flux_in_e": circulation,
                       "held_final_link_records_in_thirds": fixed_field,
                       "evolving_final_link_records_in_thirds": moving_field,
                       "deposited_rule_timing_phase": phase_read(rng, native, PAULI[:2], times, clock, radius[1], 0.),
                       "declared_action_to_phase_control": phase_read(rng, clocked, PAULI[:2], times, clock, radius[1],
                                                                      reference_rate),
                       "phase_rate_predicted_from_finite_action": reference_rate,
                       "frozen_face_feedback": {"paired_flux_readings_in_thirds": [
                           list(map(str, row)) for row in fluxes], "separate_electric_energies_from_flux": list(map(str, energies)),
                           "electric_energy_difference": str(detuning), "gap_from_energy_records": gap,
                           "phase_pointer": phase_read(rng, states, meters, times, clock, radius[1], gap),
                           "source_location_counts_from_sharp_launch": position_counts.tolist()}}
    return {"fixture": FOOTPRINT, "lower_receipt_at": [RECEIVER, 1], "chamber": 1431127699,
            "scope": "Fixed-source early/late action phase and frozen-face electric energy are declared controls. "
                     "The native evolving-field arm retains different flux records without using either phase rule.",
            "candidate_receipt_sha256": sha256(raw).hexdigest(), "triangle_in_native_ports": FACE,
            "clock_and_pointer_trials_per_setting": SHOTS, "clock_elapsed_radius": radius.tolist(),
            "receiver_hands": [{"slow_fast_xy_counts": s.tolist(), "decoded_elapsed": t.tolist()}
                               for s, t in zip(stamps, elapsed, strict=True)],
            "controls": arms, "charge_sourced_static_equilibrium": equilibrium_control()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, required=True, help="Original archived collider checkout used by the clock assay")
    parser.add_argument("--material", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert args.material or not args.write
    result = json.dumps(run(args.ldc.resolve(), args.material, args.cache), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result, "Stored field-feedback receipts differ"
    print("Verified the tagged lepton’s matched field-to-phase controls.")
