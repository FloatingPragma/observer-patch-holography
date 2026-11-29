"""Replay the N₄ proposal, including observer counts and the frozen-channel controls."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from model.candidate_laws.mamenas_visser.candidate import (
    PORT_DIMENSION as DIM,
)
from model.candidate_laws.mamenas_visser.candidate import (
    SECTORS, THETA, cell_seam_terms, channel, exchange_control, generators,
    kraus, lueders, marginals, mismatch, pair_kraus, port_vectors, probability,
    seam_kraus, seam_terms, seam_unitary,
)
from model.executable_model import carrier, rotations

SEED = 7405
SHOTS = 200_000
SWAP_WEIGHT = 0.25


def read(rng, shots, chance):
    chance = float(np.clip(chance, 0, 1))
    clicks = int(rng.binomial(shots, chance))
    return {"born_probability": chance, "yes": clicks, "no": shots - clicks}


def paired_sector_records(joint, rng, shots):
    """Retain the two observers' sector readings on the same trial."""
    labels = ("first", "second")
    outcomes = [(left, right) for left in labels for right in labels]
    chances = np.array([probability(joint, np.kron(left, right))
                        for left in SECTORS for right in SECTORS])
    chances = np.maximum(chances, 0)
    chances /= chances.sum()
    counts = rng.multinomial(shots, chances)
    return [
        {"left": left, "right": right, "born_probability": float(chance), "count": int(count)}
        for (left, right), chance, count in zip(outcomes, chances, counts, strict=True)
    ]


def overlap_records(left, right, rng, shots, alpha=0.05, reader=read):
    """Read SWAP on independent a,a / b,b / a,b preparations."""
    readings = {
        name: reader(rng, shots, (1 + probability(a, b)) / 2)
        for name, a, b in (("aa", left, left), ("bb", right, right), ("ab", left, right))
    }
    aa, bb, ab = (2 * item["yes"] / shots - 1 for item in readings.values())
    raw_phi = aa + bb - 2 * ab
    estimate = float(np.clip(raw_phi, 0, 2))
    radius = float(np.sqrt(12 * np.log(2 / alpha) / shots))
    return {
        "swap_records": readings, "raw_phi": raw_phi, "phi_estimate": estimate,
        "phi_interval": [max(0., estimate - radius), min(2., estimate + radius)],
        "alpha": alpha,
    }


def rank_one(axis, sector=0):
    ket = np.pad(axis, (3 * sector, 3 * (1 - sector)))
    return np.outer(ket, ket.conj())


def axes(vectors, edge):
    left, right = vectors[list(edge)]
    along = left + right
    normal = np.cross(left, right)
    return along / np.linalg.norm(along), normal / np.linalg.norm(normal)


def turn_reader(vectors, edge):
    along, normal = axes(vectors, edge)
    side = np.cross(normal, along)
    return rank_one(along), rank_one((along + side) / np.sqrt(2))


def click(operators, launch, detector):
    return probability(channel(operators, launch), detector)


def channel_audit(board, vectors, conjugate, rng):
    noise = rng.normal(size=(board.n, 3, 3)) + 1j * rng.normal(size=(board.n, 3, 3))
    nonzero_charges = (noise + noise.conj().swapaxes(1, 2)) / 10
    basis, _ = np.linalg.qr(rng.normal(size=(DIM, DIM)) + 1j * rng.normal(size=(DIM, DIM)))
    other = basis[:, :2] @ basis[:, :2].conj().T
    identity = np.eye(DIM)
    cases, unitary_defect, trace_defect, choi_min = 0, 0., 0., 0.
    for charges in (None, nonzero_charges):
        port_generators = generators(vectors, conjugate, charges)
        for a, b in board.seams:
            terms = seam_terms(port_generators[a], port_generators[b])
            for contrast in (0., 0.25, 0.75, 1., np.sqrt(2)):
                unitary = seam_unitary(terms, contrast)
                unitary_defect = max(unitary_defect, np.max(abs(unitary.conj().T @ unitary - identity)))
                for projectors in (SECTORS, (other, identity - other)):
                    operators = kraus(unitary, projectors)
                    trace_sum = sum(operator.conj().T @ operator for operator in operators)
                    trace_defect = max(trace_defect, np.max(abs(trace_sum - identity)))
                    columns = np.column_stack([operator.ravel(order="F") for operator in operators])
                    choi_min = min(choi_min, np.linalg.eigvalsh(columns @ columns.conj().T)[0])
                    cases += 1
    return {
        "cases": cases, "max_unitary_entry_error": unitary_defect,
        "max_kraus_completeness_entry_error": trace_defect, "minimum_choi_eigenvalue": choi_min,
    }


def turn_records(edge, vectors, rng, shots):
    launch, detector = turn_reader(vectors, edge)
    reference = SECTORS[0] / 3
    source = overlap_records(launch, reference, rng, shots, alpha=0.025)
    phi = mismatch(launch, reference)
    contrast = np.sqrt(phi)
    exact = seam_kraus(edge, contrast)
    estimated_phi = source["phi_estimate"]
    estimated = seam_kraus(edge, np.sqrt(estimated_phi))
    predicted = click(estimated, launch, detector)
    low, high = source["phi_interval"]
    phi_error = max(estimated_phi - low, high - estimated_phi)
    contrast_error = max(np.sqrt(estimated_phi) - np.sqrt(low), np.sqrt(high) - np.sqrt(estimated_phi))
    gamma, delta = cell_seam_terms(edge)
    prediction_radius = THETA * (
        np.linalg.norm(gamma, ord=2) * contrast_error + np.linalg.norm(delta, ord=2) * phi_error
    )
    held_radius = float(np.sqrt(np.log(2 / 0.025) / (2 * shots)))
    reverse = seam_kraus(edge[::-1], contrast)
    without_commutator = seam_kraus(edge, contrast, commutator=False)
    _, normal = axes(vectors, edge)
    echo_launch = rank_one(normal)
    from_source = read(rng, shots, predicted)
    held = read(rng, shots, click(exact, launch, detector))
    held["frequency"] = held["yes"] / shots
    return {
        "seam": edge, "source": source, "exact_phi": phi,
        "from_measured_contrast": from_source,
        "born_prediction_radius_from_source": prediction_radius,
        "held_click_sampling_radius": held_radius,
        "held_full": held,
        "held_reversed": read(rng, shots, click(reverse, launch, detector)),
        "held_no_commutator": read(rng, shots, click(without_commutator, launch, detector)),
        "forward_then_reverse_return": read(rng, shots, click(reverse, channel(exact, echo_launch), echo_launch)),
        "forward_then_inverse_return": read(
            rng, shots, click(kraus(sum(exact).conj().T), channel(exact, echo_launch), echo_launch),
        ),
    }


def geometry_records(board, vectors, conjugate, contrast):
    directions = [direction for edge in board.seams for direction in (edge, edge[::-1])]
    full = {edge: seam_kraus(edge, contrast) for edge in directions}
    control = {edge: seam_kraus(edge, contrast, commutator=False) for edge in directions}
    frames = {
        rotation: block_diag(*(np.linalg.lstsq(points, points[list(rotation)], rcond=None)[0].T
                               for points in (vectors, conjugate)))
        for rotation in rotations()
    }
    directed_error, sorted_shift, flips = 0., 0., 0
    for edge in board.seams:
        launch, detector = turn_reader(vectors, edge)
        reference = click(full[edge], launch, detector)
        for rotation, frame in frames.items():
            moved = tuple(rotation[p] for p in edge)
            carried_launch = frame @ launch @ frame.T
            carried_detector = frame @ detector @ frame.T
            directed_error = max(directed_error, abs(click(full[moved], carried_launch, carried_detector) - reference))
            sorted_shift = max(sorted_shift, abs(
                click(full[tuple(sorted(moved))], carried_launch, carried_detector) - reference
            ))
            flips += int(moved[0] > moved[1])

    def route_click(path, operators, launch, detector):
        for step in zip(path[:-1], path[1:], strict=True):
            launch = channel(operators[step], launch)
        return probability(launch, detector)

    faces = []
    for a, b, c in board.faces():
        va, vb, vc = vectors[[a, b, c]]
        if np.dot(np.cross(vb - va, vc - va), va) < 0:
            b, c = c, b
        path = (a, b, c, a)
        launch, detector = turn_reader(vectors, (a, b))
        faces.append({
            "route": path, "forward": route_click(path, full, launch, detector),
            "reverse": route_click(path[::-1], full, launch, detector),
            "no_commutator": route_click(path, control, launch, detector),
        })
    return {
        "proper_rotations": len(frames), "rotated_seam_tests": len(board.seams) * len(frames),
        "rotated_seams_with_reversed_order": flips, "max_directed_click_error": directed_error,
        "max_sorted_label_click_shift": sorted_shift, "face_return_probabilities": faces,
    }


def mixture_records(edge, conjugate, rng, shots):
    _, normal = axes(conjugate, edge)
    pure = rank_one(normal, sector=1)
    reference = SECTORS[1] / 3

    def adaptive(density):
        return seam_kraus(edge, np.sqrt(mismatch(density, reference)))

    half = (reference + pure) / 2
    first, last = (click(adaptive(density), density, pure) for density in (reference, pure))
    frozen = adaptive(pure)
    reference_record = read(rng, shots, first)
    pure_record = read(rng, shots, last)
    half_record = read(rng, shots, click(adaptive(half), half, pure))
    pooled_count = (reference_record["yes"] + pure_record["yes"]) / 2
    shift = (half_record["yes"] - pooled_count) / shots
    radius = float(np.sqrt(0.75 * np.log(2 / 0.05) / shots))
    return {
        "endpoint_reference": reference_record, "endpoint_pure": pure_record,
        "pooled_endpoint_probability": (first + last) / 2,
        "recomputed_at_half_mix": half_record,
        "recorded_probability_shift_95pct_interval": [shift - radius, shift + radius],
        "frozen_pooled_endpoint_probability": (click(frozen, reference, pure) + click(frozen, pure, pure)) / 2,
        "frozen_at_half_mix": read(rng, shots, click(frozen, half, pure)),
    }


def repair_records(board, edge, vectors, rng, shots):
    left, right = (projector / 3 for projector in SECTORS)
    contrast = np.sqrt(2 / 3)
    operators = seam_kraus(edge, contrast)
    source_pair = np.kron(left, right)
    after_joint = channel(pair_kraus(operators), source_pair)
    after = marginals(after_joint)
    exchange_joint = exchange_control(operators, source_pair, SWAP_WEIGHT)
    exchanged = marginals(exchange_joint)

    along, normal = axes(vectors, edge)
    within = rank_one(along), rank_one(normal)
    within_ops = seam_kraus(edge, np.sqrt(2.))
    within_after = tuple(channel(within_ops, density) for density in within)
    ports = [left if p == edge[0] else right for p in range(board.n)]
    sweep_means = [sum(mismatch(ports[a], ports[b]) for a, b in board.seams) / len(board.seams)]
    service = [(a, b, seam_kraus((a, b), contrast if edge[0] in (a, b) else 0.))
               for a, b in board.seams]
    for _ in range(8):
        for a, b, operators in service:
            ports[a], ports[b] = channel(operators, ports[a]), channel(operators, ports[b])
        sweep_means.append(sum(mismatch(ports[a], ports[b]) for a, b in board.seams) / len(board.seams))

    return {
        "opposite_sectors": {
            "before": overlap_records(left, right, rng, shots),
            "after": overlap_records(*after, rng, shots),
            "after_swap_control": overlap_records(*exchanged, rng, shots),
            "exact_phi": [mismatch(left, right), mismatch(*after), mismatch(*exchanged)],
            "paired_sector_records_after": paired_sector_records(after_joint, rng, shots),
            "paired_sector_records_after_swap": paired_sector_records(exchange_joint, rng, shots),
        },
        "within_first_sector_exact_phi": [mismatch(*within), mismatch(*within_after)],
        "cell_mean_phi_after_each_sweep": sweep_means,
    }


def commitment_records(edge, rng, shots):
    first, second = SECTORS
    ket = (np.eye(DIM)[0] + np.eye(DIM)[3]) / np.sqrt(2)
    coherent = np.outer(ket, ket)
    zero = channel(seam_kraus(edge, 0.), coherent)
    transported = channel(seam_kraus(edge, np.sqrt(2 / 3)), coherent)
    weight, post = lueders(transported, first)
    _, complement = lueders(transported, second)
    record = read(rng, shots, weight)
    repeat_first = read(rng, record["yes"], probability(post, first))
    repeat_second = read(rng, record["no"], probability(complement, second))
    absent, conditional = lueders(first / 3, second)
    return {
        "agreed_coherent_input_phi": mismatch(coherent, coherent),
        "phase_return_before": read(rng, shots, probability(coherent, coherent)),
        "phase_return_after": read(rng, shots, probability(zero, coherent)),
        "first_commitment": record, "repeat_agrees_if_first": repeat_first,
        "repeat_agrees_if_second": repeat_second,
        "impossible_record": {"probability": absent, "has_conditional_density": conditional is not None},
    }


def run(seed=SEED, shots=SHOTS):
    if shots < 1:
        raise ValueError("at least one trial is required in each cohort")
    rng = np.random.default_rng(seed)
    board = carrier.cell()
    vectors, conjugate = port_vectors()
    edge = carrier.EMITTER_SEAM["cell"]
    turn = turn_records(edge, vectors, rng, shots)
    return {
        "schema": "oph.n4_register.one_cell.v1", "seed": seed, "shots_per_cohort": shots,
        "carrier": {"ports": board.n, "seams": len(board.seams), "faces": len(board.faces())},
        "swap_control_weight": SWAP_WEIGHT, "frozen_channel": channel_audit(board, vectors, conjugate, rng),
        "commutator_click": turn, "geometry": geometry_records(board, vectors, conjugate,
                                                               np.sqrt(turn["exact_phi"])),
        "mixture": mixture_records(edge, conjugate, rng, shots),
        "repair": repair_records(board, edge, vectors, rng, shots),
        "public_records": commitment_records(edge, rng, shots),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--shots", type=int, default=SHOTS)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    if args.shots < 1:
        parser.error("--shots must be positive")
    result = json.dumps(run(args.seed, args.shots), indent=2, allow_nan=False) + "\n"
    if args.output is None:
        print(result, end="")
    else:
        args.output.write_text(result, encoding="utf-8")


if __name__ == "__main__":
    main()
