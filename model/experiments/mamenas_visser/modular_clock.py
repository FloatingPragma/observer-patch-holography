"""Compare the two material hands with a calibrated joint modular reference."""
import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo import clock
from model.candidate_laws.mamenas_visser.candidate import THETA, seam_kraus
from model.executable_model import EMITTER_SEAM, federation
from model.experiments.interval_echo_clock.modular_reference.measure import EXPOSURE, rail_certificate
from model.experiments.interval_echo_clock.publication import SCHEDULE

from .__main__ import read
from .clock_bridge import SEEDS, phase_probabilities, phase_probe

REFERENCE_SHOTS = 50_000_000
READ_SHOTS = 2_000_000


def hand_operations():
    ie_generator = -EXPOSURE * np.asarray(rail_certificate()["rail_generator"])
    ie_energies, ie_modes = np.linalg.eigh(ie_generator)
    ie = ie_modes.conj().T @ clock._dimer_pulse(EXPOSURE) @ ie_modes

    edge = EMITTER_SEAM["cell"]
    contrast = np.sqrt(2 / 3)
    mv_generator, _, _, _ = phase_probe(edge, contrast)
    energies, basis = np.linalg.eigh(THETA * mv_generator[:3, :3])
    modes = basis[:, 1:]
    mv = modes.conj().T @ sum(seam_kraus(edge, contrast))[:3, :3] @ modes
    return {"interval_echo": (ie, float(np.diff(ie_energies)[0])),
            "mamenas_visser": (mv, float(energies[2] - energies[1]))}


def log_odds(p):
    return float(np.log(p / (1 - p)))


def reference(rate, tick_time, rng):
    # Binary preparation in the ordered generator eigenbasis. Uniform is the control.
    first = 1 / (1 + np.exp(rate / tick_time))
    populations = np.array([first, 1 - first])
    counts = read(rng, REFERENCE_SHOTS, populations[1])
    measured = counts["yes"] / REFERENCE_SHOTS
    epsilon = np.sqrt(np.log(2 * 2 / 0.01) / (2 * REFERENCE_SHOTS))
    return populations, {
        "higher_generator_eigenmode": counts,
        "log_ratio": log_odds(measured),
        "log_ratio_interval": [log_odds(measured - epsilon), log_odds(measured + epsilon)],
    }


def modular_unitary(populations, t):
    return np.diag(np.exp(1j * t * np.log(populations)))


def readings(unitary):
    probe = np.ones(2) / np.sqrt(2)
    detectors = np.array([[1., 1.], [1., 1j]]) / np.sqrt(2)
    return abs(detectors.conj() @ (unitary @ probe))**2


def relative_unitary_error(native, relative):
    change = relative.conj().T @ native
    return float(np.max(abs(change - change[0, 0] / abs(change[0, 0]) * np.eye(len(change)))))


def run():
    hand = hand_operations()
    ie_rate = hand["interval_echo"][1]
    # Use the existing Interval Echo 5:1 reference as the shared calibration.
    native_tick = ie_rate / np.log(5)
    rng = np.random.default_rng(74293)
    refs = {name: reference(rate, native_tick, rng) for name, (_, rate) in hand.items()}
    ie, mv = (refs[key][1] for key in hand)
    measured_tick = ie_rate / ie["log_ratio"]
    ie_low, ie_high = ie["log_ratio_interval"]
    mv_low, mv_high = mv["log_ratio_interval"]
    interval = (ie_rate / ie_high, ie_rate / ie_low)

    joint = np.outer(refs["mamenas_visser"][0], refs["interval_echo"][0])
    correlated = joint + joint.min() / 2 * np.array([[1., -1.], [-1., 1.]])
    board = federation(0)
    held = []
    for seed in SEEDS:
        material = clock.material_replay(board, SCHEDULE, seed=seed)
        ticks = material["reunion"]["traveller"]
        accepted_bits = [event["tick"] for event in material["local_events"]]
        if ticks != sum(accepted_bits):
            raise ArithmeticError("native reunion word does not match the local clock records")
        t = ticks * native_tick
        exact = {name: np.linalg.matrix_power(pulse, ticks) for name, (pulse, _) in hand.items()}
        joint_native = np.kron(exact["mamenas_visser"], exact["interval_echo"])
        if relative_unitary_error(joint_native, modular_unitary(joint.ravel(), t)) > 1e-12:
            raise ArithmeticError("the calibrated modular action differs from joint hand evolution")

        def counts(unitary):
            return [read(rng, READ_SHOTS, round(chance, 14)) for chance in readings(unitary)]

        predicted_phase = ticks * measured_tick * mv["log_ratio"]
        phase_low, phase_high = ticks * interval[0] * mv_low, ticks * interval[1] * mv_high
        held.append({
            "interval_echo_seed": seed, "accepted_bits": accepted_bits, "published_ticks": ticks,
            "native": {name: counts(u) for name, u in exact.items()},
            "mamenas_visser_modular_prediction": phase_probabilities(predicted_phase).tolist(),
            "probability_allowance_from_reference": max(predicted_phase - phase_low, phase_high - predicted_phase) / 2,
            "tracial_mamenas_visser_reference": counts(modular_unitary(np.array([.5, .5]), t)),
            "same_five_to_one_mamenas_visser_reference": counts(modular_unitary(refs["interval_echo"][0], t)),
            "correlated_reference_by_interval_echo_eigenmode": [
                counts(modular_unitary(correlated[:, mode], t)) for mode in range(2)
            ],
        })
    return {
        "schema": "oph.n4_register.modular_clock.v1", "seed": 74293,
        "native_phase_per_accepted_tick": {name: rate for name, (_, rate) in hand.items()},
        "reference_shots": REFERENCE_SHOTS, "detector_shots": READ_SHOTS,
        "independent_reference_observations": {name: records for name, (_, records) in refs.items()},
        "modular_time_per_accepted_tick": measured_tick, "modular_time_interval_joint_99pct": interval,
        "product_reference_in_joint_energy_basis": joint.tolist(),
        "correlated_reference_with_same_marginals": correlated.tolist(),
        "held": held,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(receipt, encoding="utf-8")
    else:
        print(receipt, end="")


if __name__ == "__main__":
    main()
