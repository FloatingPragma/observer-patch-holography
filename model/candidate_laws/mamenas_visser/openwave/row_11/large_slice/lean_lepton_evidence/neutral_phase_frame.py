"""Independently calibrate in-plane phase on the archived neutral co-frame."""

import argparse
import json
from itertools import combinations
from math import log, sqrt
from pathlib import Path

import numpy as np

from .neutral_axis_leakage import fixed_phase, recorded_turns
from .neutral_partner_return import axes, enroll
from .neutral_phase_current import PAULI, TOL, move_axis


OUT = Path(__file__).with_name("neutral-phase-frame.json")
SHOTS = 2**24
SEEDS = (847301, 847309)


def circular_frame(normal, transverse):
    second = np.cross(normal, transverse)
    return np.stack((transverse + 1j*second, transverse - 1j*second), axis=1) / sqrt(2)


def projector_from_counts(counts):
    diagonal = (1 - 2 * counts[:3] / SHOTS)
    observed = np.diag(diagonal)
    for index, (i, j) in enumerate(combinations(range(3), 2), start=3):
        observed[i, j] = observed[j, i] = 1 - 2 * counts[index] / SHOTS - (diagonal[i]+diagonal[j])/2
    return np.linalg.eigh(observed)[1][:, -1]


def laboratory_frames(turn, axis, transverse, rng, radius):
    identity = np.eye(3)
    standards = np.array([*identity, *((a+b)/sqrt(2) for a,b in combinations(identity, 2))])
    references = np.stack((axis, (axis+transverse)/sqrt(2)), axis=1)
    probabilities = np.clip((1-(standards @ turn @ references)**2)/2, 0, .5)
    assert axis @ turn @ axis > .9
    counts = rng.binomial(SHOTS, probabilities)
    assert np.max(abs(counts / SHOTS - probabilities)) < radius
    moved_axis = projector_from_counts(counts[:, 0])
    moved_axis *= np.sign(axis @ moved_axis)
    diagonal = projector_from_counts(counts[:, 1])
    diagonal *= np.sign(diagonal @ moved_axis)
    moved_transverse = diagonal - (diagonal @ moved_axis)*moved_axis
    moved_transverse /= np.linalg.norm(moved_transverse)

    # The axial-only arm fixes the remaining rotation by using the shortest
    # real rotation between the two axial lines.
    wedge = np.cross(axis, moved_axis)
    cross = np.cross(wedge, identity).T
    parallel = identity + cross + cross @ cross / (1 + axis @ moved_axis)
    np.testing.assert_allclose(parallel @ axis, moved_axis, atol=TOL, rtol=0)
    return counts.tolist(), {
        "axial_only": circular_frame(moved_axis, parallel @ transverse),
        "independent_phase_reference": circular_frame(moved_axis, moved_transverse),
    }


def delivered_amplitudes(code, axis, turn, marked_partner):
    """Read the actual charge change and donor-host return before polarization."""
    pending = np.zeros((2, 6, 6, 6), complex)
    pending[:, :3, :3, 3:] = np.einsum("ia,j,k->aijk", code, axis, marked_partner) / sqrt(2)
    rotated_axis = turn @ axis
    service = np.eye(6, dtype=complex)
    service[:3, :3] = turn
    delivered = []
    for sign1 in (1, -1):
        pair = (pending + sign1*pending.swapaxes(1, 2))/2
        pair = move_axis(move_axis(pair, service, 1), service, 2)
        for sign2 in (1, -1):
            output = (pair + sign2*pair.swapaxes(2, 3))/2
            signed_charge = output[:, :3, 3:, :3]
            branch = np.einsum("d,adrc->arc", rotated_axis.conj(), signed_charge)
            matrix = branch.transpose(0, 2, 1).reshape(6, 3)
            np.testing.assert_allclose(np.linalg.norm(matrix)**2, 1/16, atol=TOL, rtol=0)
            delivered.append(matrix)
    return delivered


def measure(delivered, frame, rng, radius):
    readback = np.kron(np.eye(2), frame.conj().T)
    accepted = [readback @ branch for branch in delivered]
    density = sum(branch @ branch.conj().T for branch in accepted)
    probability = float(density.trace().real)
    # Two-side contrast settings, all four coincidences and the refusal.
    counts, correlations, admissions = [], [], []
    for pauli in PAULI:
        levels = [(np.eye(2)+s*pauli)/2 for s in (1,-1)]
        pairs = [np.trace(density @ np.kron(a, b)).real for a in levels for b in levels]
        p = np.clip([*pairs, 1-probability], 0, 1)
        row = rng.multinomial(SHOTS, p / p.sum())
        counts.append(row.tolist())
        correlations.append(float(row @ np.array([1,-1,-1,1,0]) / SHOTS))
        admissions.append(float(sum(row[:4]) / SHOTS))
    p_read = sum(admissions)/3
    x, y, z = correlations
    bell_read = (p_read + x-y+z)/4
    reference = np.eye(2).ravel()/sqrt(2)
    exact_bell = np.vdot(reference, density @ reference).real
    assert abs(bell_read-exact_bell) < radius
    assert abs(p_read-probability) < radius
    return {"counts_by_axis_pp_pm_mp_mm_refused": counts,
            "admission_probability": round(probability, 12),
            "joint_Bell_probability_per_original_start": round(float(exact_bell), 12),
            "conditional_Bell_fidelity": round(float(exact_bell/probability), 12),
            "conditional_fidelity_lower_bound": round(max(0, (bell_read-radius)/(p_read+radius)), 12),
            "conditional_fidelity_upper_bound": round(min(1, (bell_read+radius)/(p_read-radius)), 12)}


def run():
    _, first_gateway, _, booking = enroll()
    circular, _, axial = axes(first_gateway[:3, :3])
    axis = fixed_phase(axial).real
    transverse = fixed_phase(circular[:, 0]).real * sqrt(2)
    code = circular_frame(axis, transverse)
    dates = list(recorded_turns(booking))[1:]
    # Calibration counts and confirmatory Pauli/admission readouts use
    # separate banks. Allocate half of the family error to each stage.
    calibration_radius = sqrt(log(2*len(dates)*len(SEEDS)*12/.005)/(2*SHOTS))
    read_radius = sqrt(2*log(2*len(dates)*len(SEEDS)*2*6/.005)/SHOTS)
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    for date, internal, shared, _entrance, gateway in dates:
        turn = gateway[:3, :3].real
        offered = delivered_amplitudes(code, axis, turn, np.eye(3)[0])
        readings = []
        for lab in labs:
            counts, frames = laboratory_frames(turn, axis, transverse, lab, calibration_radius)
            observations = {name: measure(offered, frame, lab, read_radius) for name, frame in frames.items()}
            assert observations["independent_phase_reference"]["conditional_fidelity_lower_bound"] > .99
            assert observations["axial_only"]["conditional_fidelity_upper_bound"] < .96
            readings.append({"six_analyzers_by_two_calibration_preparations": counts, **observations})
        rows.append({"sweep": date, "archived_first_internal_and_gateway_bytes": [internal, shared],
                     "stations": readings})
    return {"booking": booking, "shots_per_bank": SHOTS, "bank_seeds": SEEDS,
            "calibration_probability_margin": round(calibration_radius, 12),
            "joint_Bell_and_admission_probability_margin": round(read_radius, 12), "held": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(receipt)
    elif json.loads(receipt) != json.loads(OUT.read_text()):
        raise SystemExit("Transported phase-frame comparison differs from the deposited receipt")
    print("Verified seven booked frames with independently read axial and transverse standards.")
