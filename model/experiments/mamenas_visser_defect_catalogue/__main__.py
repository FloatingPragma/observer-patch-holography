"""Catalogue the sharp sector records and test transfer on the 12-port cell."""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.interval_echo import candidate as echo
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell, rotations

RECEIPT = Path(__file__).with_name("catalogue.json")
SHOTS = 65_536
SEED = 140705
EDGE = (0, 1)
CONTRAST = np.sqrt(2 / 3)
SWAP_WEIGHT = 1 / 4


def word(mask, n):
    return "".join(str((int(mask) >> port) & 1) for port in range(n))


def components(selected, neighbours):
    remaining = set(selected)
    count = 0
    while remaining:
        count += 1
        frontier = [remaining.pop()]
        for port in frontier:
            next_ports = remaining.intersection(neighbours[port])
            remaining.difference_update(next_ports)
            frontier.extend(next_ports)
    return count


def aperture_records(representatives, images, turns, n):
    """Recover all joint histograms from exact all-second-sector moments."""
    weights = np.array([int(mask).bit_count() for mask in representatives])
    oriented_words = images[representatives]
    apertures = representatives[None, :, None]
    counts = np.count_nonzero((oriented_words[:, None, :] & apertures) == apertures, axis=2)
    widths = []
    first_resolving_width = np.zeros(len(representatives), dtype=int)
    previous_ties = None
    for width in range(1, n + 1):
        setting = (weights > 0) & (weights <= width)
        groups = {}
        for row, signature in enumerate(counts[:, setting]):
            groups.setdefault(tuple(signature), []).append(row)
        unique = [rows[0] for rows in groups.values() if len(rows) == 1]
        unset = [row for row in unique if not first_resolving_width[row]]
        first_resolving_width[unset] = width
        widths.append({"ports": width, "record_classes": len(groups), "resolved_shapes": len(unique)})
        if len(unique) == len(representatives):
            break
        previous_ties = next(rows for rows in groups.values() if len(rows) > 1)

    left, right = previous_ties[:2]
    deciding = int(representatives[np.flatnonzero((weights == width) & (counts[left] != counts[right]))[0]])
    ports = [port for port in range(n) if deciding >> port & 1]
    charts = (tuple(range(n)), next(turn for turn in turns if turn[0] != 0))
    witness = {
        "words": [word(representatives[row], n) for row in (left, right)],
        "identical_histograms_through_ports": width - 1,
        "deciding_port_banks": [
            {
                "ports": [chart[p] for p in ports],
                "counts": [
                    dict(sorted(Counter(
                        "".join(str(int(image) >> chart[p] & 1) for p in ports)
                        for image in oriented_words[row]
                    ).items()))
                    for row in (left, right)
                ],
            }
            for chart in charts
        ],
    }
    return widths, witness, first_resolving_width


def shapes(board, turns):
    masks = np.arange(1 << board.n, dtype=np.int64)
    powers = 1 << np.arange(board.n, dtype=np.int64)
    bits = ((masks[:, None] & powers) != 0).astype(np.int64)
    images = bits @ (1 << np.asarray(turns)).T
    canonical = images.min(axis=1)
    representatives = masks[canonical == masks]
    sizes = np.bincount(canonical)
    fixed = np.count_nonzero(images == masks[:, None], axis=0)
    if int(fixed.sum()) != len(turns) * len(representatives):
        raise ArithmeticError("the orbit census differs from the fixed-word count")
    widths, witness, resolving = aperture_records(representatives, images, turns, board.n)
    rows = []
    for mask, read_width in zip(representatives, resolving, strict=True):
        stock = bits[mask]
        unlike = [(a, b) for a, b in board.seams if stock[a] != stock[b]]
        rows.append({
            "word": word(mask, board.n),
            "orientations": int(sizes[mask]),
            "second_sector_ports": int(stock.sum()),
            "components_by_sector": [
                components(np.flatnonzero(stock == bit), board.neighbours) for bit in (0, 1)
            ],
            "unlike_seams": len(unlike),
            "swaps_changing_shape": sum(int(canonical[mask ^ powers[a] ^ powers[b]] != mask) for a, b in unlike),
            "ports_resolving_hidden_orientation": int(read_width),
        })
    return {
        "total_words": len(masks),
        "proper_rotations": len(turns),
        "shapes": len(rows),
        "protected_shapes": len(rows),
        "rotations_by_fixed_words": dict(sorted(Counter(map(int, fixed)).items())),
        "shape_counts_by_second_sector_ports": dict(sorted(Counter(row["second_sector_ports"] for row in rows).items())),
        "shapes_protected_under_arbitrary_endpoint_swaps": sum(row["swaps_changing_shape"] == 0 for row in rows),
        "hidden_orientation_apertures": widths,
        "four_port_witness": witness,
    }, rows


def protection_check(board):
    """Pull back every sector label and Kraus outcome on the registered service grid."""
    endpoint_operators = {}
    identity = np.eye(mv.PORT_DIMENSION**2)
    fixed_constraints = [[] for _ in range(board.n)]
    max_residual = 0.
    contrasts = (0., .25, .75, 1., np.sqrt(2.))
    for edge in board.seams:
        for oriented in (edge, edge[::-1]):
            for contrast in contrasts:
                operators = mv.seam_kraus(oriented, contrast)
                if contrast in (0., .25):
                    dual = sum(np.kron(operator.T, operator.conj().T) for operator in operators)
                    fixed_constraints[oriented[0]].append(dual - identity)
                for outcome, operator in enumerate(operators):
                    for bit, effect in enumerate(mv.SECTORS):
                        wanted = effect if bit == outcome else np.zeros_like(effect)
                        residual = operator.conj().T @ effect @ operator - wanted
                        max_residual = max(max_residual, float(np.abs(residual).max()))
            for contrast in (0., CONTRAST):
                endpoint_operators[oriented, contrast] = mv.seam_kraus(oriented, contrast)
    if max_residual > 1e-13:
        raise ArithmeticError("a registered Kraus outcome changed the sector pullback")
    dimensions = [
        int(np.count_nonzero(np.linalg.svd(np.vstack(constraints), compute_uv=False) <= 1e-10))
        for constraints in fixed_constraints
    ]
    if dimensions != [2] * board.n:
        raise ArithmeticError("the scanned common fixed effect space differs from the two sector labels")
    return {
        "oriented_seams": 2 * len(board.seams),
        "contrasts": list(contrasts),
        "max_pullback_error_below": 1e-13,
        "fixed_single_port_effect_dimensions_at_contrasts_0_and_0_25": dimensions,
    }, endpoint_operators


def rounded_probability(chance):
    """Round precision below the simulated count resolution."""
    if not -1e-13 <= chance <= 1 + 1e-13:
        raise ArithmeticError(f"invalid detector probability {chance}")
    return max(0., min(1., round(float(chance), 12)))


def binary_record(chance, rng):
    probability = rounded_probability(chance)
    hits = int(rng.binomial(SHOTS, probability))
    return {"probability": probability, "hits": hits, "misses": SHOTS - hits}


def sharp_pair_records(board, turns, operators, rng):
    """Read two equal-mismatch sources using two physical port charts."""
    distances = shortest_path(board.adjacency(), directed=False, unweighted=True).astype(int)
    charts = (tuple(range(board.n)), next(turn for turn in turns if turn[0] != 0))
    distance_rows = []
    for distance in (2, 3):
        pair = (0, int(np.flatnonzero(distances[0] == distance)[0]))
        unlike = sum((a in pair) != (b in pair) for a, b in board.seams)
        banks = []
        for chart in charts:
            occupied = {chart[p] for p in pair}
            labels = [int(p in occupied) for p in range(board.n)]
            states = [mv.SECTORS[bit] / 3 for bit in labels]
            schedule = [(chart[a], chart[b]) for a, b in board.seams]
            for _ in range(8):
                for a, b in schedule:
                    local = operators[(a, b), CONTRAST if labels[a] != labels[b] else 0.]
                    states[a] = mv.channel(local, states[a])
                    states[b] = mv.channel(local, states[b])
            return_probability = np.prod([
                mv.probability(state, mv.SECTORS[bit]) for state, bit in zip(states, labels, strict=True)
            ])
            banks.append({
                "physical_word": "".join(map(str, labels)),
                "physical_pair": sorted(occupied),
                "original_word_read": binary_record(return_probability, rng),
            })
        distance_rows.append({
            "charted_pair": list(pair), "distance": distance, "unequal_seams": unlike,
            "sum_of_squared_mismatches": str(Fraction(2 * unlike, 3)), "after_full_sweeps": 8, "charts": banks,
        })
    return distance_rows


def endpoint_records(probabilities, rng):
    probabilities = [rounded_probability(value) for value in probabilities]
    if abs(sum(probabilities) - 1.) > 1e-12:
        raise ArithmeticError("the paired detector outcomes do not exhaust its probability")
    counts = rng.multinomial(SHOTS, probabilities)
    return {
        word: {"probability": p, "count": int(count)}
        for word, p, count in zip(("00", "01", "10", "11"), probabilities, counts, strict=True)
    }


def transfer_records(operators, rng):
    source = np.kron(mv.SECTORS[1] / 3, mv.SECTORS[0] / 3)
    native = mv.channel(mv.pair_kraus(operators), source)
    controlled = mv.exchange_control(operators, source, SWAP_WEIGHT)
    pair_effects = [np.kron(a, b) for a, b in product(mv.SECTORS, repeat=2)]
    law = echo.native_law
    launch = law.SRC.index((1, 0))
    generator = law.seam_term(echo.KAPPA)
    free, mismatch = law.local_term_parts()
    full_blank_columns = (free + echo.KAPPA * mismatch)[:, :law.N_SRC]
    reduced_columns = np.pad(generator, ((0, law.DIM - law.N_SRC), (0, 0)))
    if not np.allclose(full_blank_columns, reduced_columns, atol=1e-13, rtol=0):
        raise ArithmeticError("the native Interval Echo pulse lacks the declared blank-seam reduction")
    end = expm(-.5j * np.pi * generator)[:, launch]
    # One addressed blank-seam contact. The sharp load meter reads both ends.
    echo_probabilities = [abs(end[law.SRC.index(pair)])**2 for pair in product((0, 1), repeat=2)]
    return {
        "ordered_seam": list(EDGE),
        "launch_word": "10",
        "mamenas_visser_contrast_squared": "2/3",
        "mamenas_visser_record": endpoint_records([mv.probability(native, p) for p in pair_effects], rng),
        "swap_control_probability": SWAP_WEIGHT,
        "swap_control_record": endpoint_records([mv.probability(controlled, p) for p in pair_effects], rng),
        "interval_echo_addressed_exposure": "pi/2",
        "interval_echo_record": endpoint_records(echo_probabilities, rng),
    }


def phase_records(operators, rng):
    gamma, delta = mv.cell_seam_terms(EDGE)
    generator = (1j * CONTRAST * gamma + CONTRAST**2 * delta)[:3, :3]
    levels, modes = np.linalg.eigh(generator)
    zero, upper = [np.pad(mode, (0, mv.PORT_DIMENSION - 3)) for mode in modes[:, 1:].T]
    quadrature = (zero + 1j * upper) / np.sqrt(2)
    effect = np.outer(quadrature, quadrature.conj())
    reference = mv.SECTORS[0] / 3
    records = []
    for sign in (+1, -1):
        ket = (zero + sign * upper) / np.sqrt(2)
        launch = np.outer(ket, ket.conj())
        joint = np.kron(launch, reference)
        source, receiver = mv.marginals(mv.channel(mv.pair_kraus(operators), joint))
        _, control_receiver = mv.marginals(mv.exchange_control(operators, joint, SWAP_WEIGHT))
        records.append({
            "launch_relative_sign": sign,
            "source_quadrature": binary_record(mv.probability(source, effect), rng),
            "receiver_quadrature": binary_record(mv.probability(receiver, effect), rng),
            "receiver_quadrature_with_swap": binary_record(mv.probability(control_receiver, effect), rng),
        })
    return {
        "booked_contrast_squared_both_launches": "2/3",
        "phase_per_contact": round(float(mv.THETA * (levels[2] - levels[1])), 12),
        "cohorts": records,
    }


def measure():
    board, turns = cell(), rotations()
    counts, rows = shapes(board, turns)
    pullback, operators = protection_check(board)
    rng = np.random.default_rng(SEED)
    seam_operators = operators[EDGE, CONTRAST]
    return {
        "schema": "oph.n4_register.protected_defect_catalogue.v1",
        "candidate": mv.NAME,
        "shots_per_bank": SHOTS,
        "seed": SEED,
        "sharp_cell": counts,
        "shapes": rows,
        "local_kraus_audit": pullback,
        "two_distance_records": sharp_pair_records(board, turns, operators, rng),
        "position_transfer": transfer_records(seam_operators, rng),
        "phase_transfer": phase_records(seam_operators, rng),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    file_mode = parser.add_mutually_exclusive_group()
    file_mode.add_argument("--word", help="look up a 12-port word in the supplied chart")
    file_mode.add_argument("--particle", metavar="NAME", help="look up a Standard Model type, nucleon, conjugate or gluon direction")
    file_mode.add_argument("--elementary", action="store_true", help="list the 17 particle comparisons")
    file_mode.add_argument("--assignments", action="store_true", help="list the closest candidates for 17 elementary types and both nucleons")
    file_mode.add_argument("--histories", action="store_true", help="read the catalogue inferred by two blinded observers")
    file_mode.add_argument("--inventory", nargs="?", const="", metavar="LOT",
                           help="list the observer catalogue or look up the readings for an anonymous lot")
    file_mode.add_argument("--write", action="store_true", help="regenerate catalogue.json")
    file_mode.add_argument("--check", action="store_true", help="verify catalogue.json against a fresh replay")
    args = parser.parse_args(argv)
    if args.inventory is not None:
        from .observer_catalogue.__main__ import RECEIPT as inventory_receipt, catalogue, lookup as lookup_lot

        data = json.loads(inventory_receipt.read_text())
        try:
            entry = lookup_lot(data, args.inventory) if args.inventory else catalogue(data)
        except ValueError as error:
            parser.error(str(error))
        print(json.dumps(entry, indent=2))
        return
    if args.histories:
        from .particle_search.observer_histories import RECEIPT as history_receipt, catalogue_entries

        print(json.dumps(catalogue_entries(json.loads(history_receipt.read_text())), indent=2))
        return
    if args.particle is not None or args.elementary or args.assignments:
        from .particle_search.__main__ import RECEIPT as particle_receipt, lookup

        inventory = json.loads(particle_receipt.read_text())
        try:
            if args.assignments:
                selected = inventory["species"] + inventory["composite_candidates"]
            else:
                selected = inventory["species"] if args.elementary else lookup(inventory, args.particle)
        except ValueError as error:
            parser.error(str(error))
        print(json.dumps(selected, indent=2, ensure_ascii=False))
        return
    result = measure()
    if args.word is not None:
        if len(args.word) != 12 or set(args.word) - {"0", "1"}:
            parser.error("supply a 12-character binary word without --write or --check")
        mask = min(
            sum(1 << turn[p] for p, bit in enumerate(args.word) if bit == "1")
            for turn in rotations()
        )
        result = next(row for row in result["shapes"] if row["word"] == word(mask, 12))
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(text, encoding="utf-8")
    elif args.check:
        if text != RECEIPT.read_text(encoding="utf-8"):
            raise SystemExit("the replay differs from catalogue.json")
        print("The catalogue matches the replay.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
