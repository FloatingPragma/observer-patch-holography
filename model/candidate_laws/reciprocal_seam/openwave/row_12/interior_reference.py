"""Read the delivered colour against its original partner across one addressed interior pulse."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ..row_02.defect_comparison.blind_spectroscopy.phase_access import port_pulses
from ..row_13.dressed_release import Chamber, KAPPA, labelled_routes
from .colour_string_tests.loop_return import ARCHIVE, EXPECTED_MANIFEST, RELEASE, RUN, chart_register, check, inputs
from .colour_string_tests.single_end_loop import readable_inventory, separating_route

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "interior-reference.json"
SHOTS = 32768
SEED = 2026120412


def carry(route, interior, pulse, use_native):
    """Propagate complete input columns. Every colour sees the same pointer word."""
    columns = []
    common_writes = None
    for original in range(1, 4):
        labels = dict.fromkeys(route, 4)  # upper weak pilots are neutral
        labels[route[0]] = original
        writes = {}
        column = np.eye(3, dtype=complex)[:, original - 1]
        for left, right in zip(route, route[1:]):
            moving, pilot = labels[left], labels[right]
            check(moving == original and pilot == 4, "Changed corridor custody")
            if use_native:
                (quiet,) = repair_terms(moving, pilot)
                check((quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (moving, pilot, 0, 1),
                      "Quiet comparison changed a stock or its phase")
                term = swap_term(moving, pilot)
                next_left, next_right, current = term.left, term.right, term.flux
                check(term.amplitude == 1 and term.collar is None, "Changed transfer amplitude")
            else:
                next_left, next_right = pilot, moving
                current = CHARGE_THIRDS[pilot] - CHARGE_THIRDS[moving]
            labels[left], labels[right] = next_left, next_right
            writes[left, right], writes[right, left] = current, -current
            if right == interior:
                column = pulse @ column
        check(labels[route[-1]] == original and all(labels[p] == 4 for p in route[:-1]),
              "Wrong final address or background")
        if common_writes is not None:
            check(writes == common_writes, "A flux/custody record distinguishes the three colours")
        common_writes = writes
        columns.append(column)
    return np.column_stack(columns), common_writes


def local_readers():
    z = np.arange(3)
    omega = np.exp(2j * np.pi / 3)
    bases = [np.eye(3)] + [omega ** (j * z[:, None] ** 2 + np.outer(z, z)) / sqrt(3)
                            for j in range(3)]
    # Receiver uses B, the held partner its conjugate in the enrolled comparison frame.
    reads = [np.kron(b.conj().T, b.T) for b in bases]
    equal = sum(read[[0, 4, 8]].conj().T @ read[[0, 4, 8]] for read in reads)
    phi = np.eye(3).reshape(-1) / sqrt(3)
    check(np.allclose(equal, np.eye(9) + 3 * np.outer(phi, phi)), "Four-basis calibration failed")
    return reads, phi


def trials(channel, idle, undo, rechart):
    readers, phi = local_readers()
    joint = np.kron(channel, np.eye(3))
    corrected = np.kron(undo, np.eye(3)) @ joint
    idle_joint = np.kron(idle, np.eye(3))
    phi_density = np.outer(phi, phi)
    dephased = np.diag(np.diag(phi_density))
    arms = {
        "idle": idle_joint @ phi_density @ idle_joint.conj().T,
        "interior_pulse": joint @ phi_density @ joint.conj().T,
        "matched_inverse_at_receiver": corrected @ phi_density @ corrected.conj().T,
        "unread_colour_copy_then_matched_inverse": corrected @ dephased @ corrected.conj().T,
        "uncorrelated_replacement_then_matched_inverse": np.eye(9) / 9,
    }
    expected = [1, 1 / 9, 1, 1 / 3, 1 / 9]
    radius = sqrt(log(2 * len(arms) * len(readers) / 0.01) / (2 * SHOTS))
    rng = np.random.default_rng(SEED)
    results = {}
    for (name, density), fidelity in zip(arms.items(), expected, strict=True):
        counts, equals = [], []
        basis_change = np.kron(rechart, np.eye(3))
        recharted_density = basis_change @ density @ basis_change.conj().T
        for read in readers:
            probabilities = np.real(np.diag(read @ density @ read.conj().T))
            local = read @ basis_change.conj().T
            check(np.max(abs(np.diag(local @ recharted_density @ local.conj().T) - probabilities)) < 1e-12,
                  "Passive change of the receiving coordinates changed a detector probability")
            probabilities = np.maximum(probabilities, 0)
            probabilities /= probabilities.sum()
            draw = rng.multinomial(SHOTS, probabilities)
            same = probabilities[[0, 4, 8]].sum()
            check(abs(draw[[0, 4, 8]].sum() / SHOTS - same) <= radius, "Coincidence gate failed")
            counts.append(draw.tolist())
            equals.append(float(same))
        inferred = (sum(equals) - 1) / 3
        check(abs(inferred - fidelity) < 1e-12, "Held-reference return differs")
        results[name] = dict(equal_probabilities=[round(p, 12) for p in equals],
                             nine_colour_counts_each_basis=counts,
                             inferred_reference_return=round(inferred, 12))
    return dict(shots_each_basis=SHOTS, seed=SEED, simultaneous_99_equal_probability_radius=radius,
                settings=results)


def coherent_control():
    """Compare the complete three-stock singlet generator, including every signed path."""
    chamber = Chamber()
    transitions = 0
    for sites in combinations(range(36), 3):
        occupied = set(sites)
        diagonal = 0
        rivals = []
        for edge, (a, b) in enumerate(chamber.edges):
            left, right = a in occupied, b in occupied
            if left and right:
                diagonal += 2  # (I - exchange) on an antisymmetric colour pair
            elif left != right:
                diagonal += 2 * KAPPA + 1
                other = b if left else a
                departed = a if left else b
                dest = tuple(sorted((occupied - {departed}) | {other}))
                # A passive colour permutation exchanges places with every intervening stock.
                sign = (-1) ** sum(a < v < b for v in sites)
                rivals.append((dest, -sign, edge, int(right) - int(left)))
        native = chamber.moves(sites)
        check(native[0] == (sites, diagonal, None, 0) and sorted(rivals) == sorted(native[1:]),
              "A material amplitude or oriented electric shift differs")
        transitions += len(rivals)
    saved = json.loads((HERE.parent / "row_13/dressed-release.json").read_bytes())
    check(saved["native_manifest_sha256"] == EXPECTED_MANIFEST, "Different dressed release archive")
    witness = saved["triangular_witness"]
    even, odd = labelled_routes(chamber.face, tuple(witness["sites"]), witness["signed_word"])
    power = sum(abs(v) for _, _, v in witness["signed_word"])
    amplitude = (-1) ** power * (even - odd)
    check(amplitude == witness["matrix_element_of_2H_power"] == -924, "Resolved witness differs")
    return dict(material_columns=7140, directed_vacancy_hops=transitions,
                electric_seams=len(chamber.edges), witness_order=power, witness_coefficient=amplitude,
                even_labelled_paths=even, odd_labelled_paths=odd)


def experiment(archive):
    chart, arrays, manifest, perimeter_digest = inputs(archive)
    gates, route = separating_route(chart, arrays)
    interior = (gates[1]["peer"], gates[1]["arrival_mouth"])
    frames = [np.array(m.evalf(), dtype=float).T for m in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    signed = port_pulses(frames)
    forward = np.linalg.matrix_power(signed[interior[1], +1][0], 6)
    undo = np.linalg.matrix_power(signed[interior[1], -1][0], 6)
    channel, writes = carry(route, interior, forward, True)
    rival, reference_writes = carry(route, interior, forward, False)
    idle, idle_writes = carry(route, interior, np.eye(3), True)
    check(np.max(abs(channel - rival)) < 1e-12 and writes == reference_writes == idle_writes,
          "A colour column or signed electric record differs from the ordinary-dressing control")
    _, rotations, chart_digest = chart_register()
    rechart = rotations[gates[0]["signed_booked_chart_if_measured"]]
    external = {(a[0], b[0]): int(v) for (a, b), v in writes.items() if a[0] != b[0]}
    cuts = [readable_inventory(chart, arrays, [address], external, turn)
            for address, turn in ((route[0][0], -1), (route[-1][0], 1))]
    return dict(release=RELEASE, run=RUN, native_manifest_sha256=sha256((archive / "manifest.json").read_bytes()).hexdigest(),
                native_input_sha256={name: manifest["files"][f"{RUN}/material/{name}"]["sha256"]
                                     for name in sorted(arrays)},
                neutral_reference_cut_sha256=perimeter_digest, source_gateways=gates, physical_ports=route,
                interior_pulse_address=interior, endpoint_cuts=cuts,
                comparison_chart_sha256=chart_digest, colour_and_winding=trials(channel, idle, undo, rechart),
                coherent_three_colour_chamber=coherent_control())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--record", action="store_true", help="Write the research receipt")
    args = parser.parse_args()
    result = experiment(args.archive)
    raw = json.dumps(result, indent=2) + "\n"
    if args.record:
        OUTPUT.write_text(raw)
    else:
        check(OUTPUT.read_text() == raw, "Deposited interior reference result changed")
    print(result["coherent_three_colour_chamber"])
    print({k: v["inferred_reference_return"] for k, v in result["colour_and_winding"]["settings"].items()})
