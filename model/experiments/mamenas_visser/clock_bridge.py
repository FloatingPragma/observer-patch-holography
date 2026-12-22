"""Read an N₄ phase register against booked Interval Echo clock ticks."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser.candidate import (
    PORT_DIMENSION, THETA, cell_seam_terms, channel, probability, seam_kraus,
)
from model.executable_model import EMITTER_SEAM, federation
from model.experiments.interval_echo_clock.publication import SCHEDULE

from .__main__ import read

SEEDS = (31, 2026112301)
SHOTS = 80_000


def projector(ket):
    return np.outer(ket, ket.conj())


def phase_probe(edge, contrast):
    gamma, delta = cell_seam_terms(edge)
    generator = 1j * contrast * gamma + contrast**2 * delta
    energies, modes = np.linalg.eigh(generator[:3, :3])
    centre, upper = (np.pad(mode, (0, PORT_DIMENSION - 3)) for mode in modes[:, 1:].T)
    in_phase = projector((centre + upper) / np.sqrt(2))
    quadrature = projector((centre + 1j * upper) / np.sqrt(2))
    return generator, projector(upper), (in_phase, quadrature), THETA * (energies[2] - energies[1])


def phase_probabilities(phase):
    return (1 + np.array([np.cos(phase), np.sin(phase)])) / 2


def follow_bits(operators, bits, launch, detectors, step):
    """Revisit the registered seam on each positive record and hold on zero."""
    density = launch
    actual = [probability(density, effect) for effect in detectors]
    accepted, worst = 0, 0.
    for bit in bits:
        if bit:
            density = channel(operators, density)
            accepted += 1
            actual = [probability(density, effect) for effect in detectors]
        worst = max(worst, float(np.max(np.abs(actual - phase_probabilities(accepted * step)))))
    if worst > 1e-12:
        raise ArithmeticError("the discrete seam and continuous hand disagree on the protected register")
    return actual


def run():
    edge = EMITTER_SEAM["cell"]
    contrast = np.sqrt(2 / 3)
    operators = seam_kraus(edge, contrast)
    generator, upper, detectors, step = phase_probe(edge, contrast)
    launch = detectors[0]
    alias = generator + (2 * np.pi / THETA) * upper
    if not np.allclose(expm(1j * THETA * alias), sum(operators), rtol=0, atol=1e-12):
        raise ArithmeticError("integer-tick control has a different unitary")
    half_tick = []
    for hamiltonian in (generator, alias):
        half = expm(0.5j * THETA * hamiltonian)
        half_tick.append(round(probability(half @ launch @ half.conj().T, launch), 12))
    rank = int(np.linalg.matrix_rank(sum(np.kron(k.conj(), k) for k in operators)))

    board = federation(0)
    rng = np.random.default_rng(8401)
    specimens = []
    for seed in SEEDS:
        material = material_replay(board, SCHEDULE, seed=seed)
        events = material["local_events"]
        accepted = [event["tick"] for event in events]
        primary = [event["primary"] for event in events]
        home = [event["home_tick"] for event in events]
        if material["reunion"] != {"traveller": sum(accepted), "home": sum(home)}:
            raise ArithmeticError("the accepted tick words disagree with the native reunion reading")

        def bank(bits):
            distribution = follow_bits(operators, bits, launch, detectors, step)
            return {name: read(rng, SHOTS, round(chance, 12))
                    for name, chance in zip(("in_phase", "quadrature"), distribution, strict=True)}

        specimens.append({
            "interval_echo_seed": seed,
            "public_reunion": material["reunion"],
            "traveller_accepted_bits": accepted,
            "traveller_primary_bits": primary,
            "home_accepted_bits": home,
            "traveller_reads": bank(accepted),
            "traveller_all_primaries_control": bank(primary),
            "home_reads": bank(home),
        })
    return {
        "schema": "oph.n4_register.interval_echo_clock.v1",
        "public_interval_echo_schedule": list(SCHEDULE), "interval_echo_cells": board.cells,
        "n4_seam": list(edge), "n4_calibrated_phi": 2 / 3,
        "n4_phase_per_accepted_tick": round(float(step), 12),
        "half_tick_return": {"declared_generator": half_tick[0], "integer_alias": half_tick[1]},
        "dimension_of_matrix_algebra": PORT_DIMENSION**2, "one_step_linear_rank": rank,
        "shots_per_setting": SHOTS, "specimens": specimens,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output is None:
        print(result, end="")
    else:
        args.output.write_text(result, encoding="utf-8")


if __name__ == "__main__":
    main()
