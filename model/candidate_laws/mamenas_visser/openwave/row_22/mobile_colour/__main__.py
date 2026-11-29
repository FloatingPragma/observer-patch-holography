"""Enumerate both orientations of every material move on the complete cell."""
import argparse
import hashlib
import json
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from ..colour_clock import OTHER, TRACE

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (221731, 221759)


def separations(board):
    distances = {}
    for start in range(board.n):
        seen = {start: 0}
        pending = deque([start])
        while pending:
            a = pending.popleft()
            for b in board.neighbours[a]:
                if b not in seen:
                    seen[b] = seen[a] + 1
                    pending.append(b)
        distances.update({(start, end): value for end, value in seen.items() if start < end})
    return distances


def compare(colour):
    ray = colour.reshape(3, 3)
    minus = np.sum(abs((ray - ray.T) / 2)**2)
    value = Fraction(float(minus)).limit_denominator(12)
    if abs(float(value) - minus) > 1e-14:
        raise ValueError("the stated colour pair has a different comparison law")
    return value


def outcome_bank(probabilities, readers):
    if sum(probabilities) != 1 or min(probabilities) < 0:
        raise ValueError("incomplete colour outcome bank")
    return {"probabilities": [str(p) for p in probabilities],
            "draws": [r.multinomial(SHOTS, list(map(float, probabilities))).tolist() for r in readers]}


def move_table(board, pairs, distances, biased):
    matrix = {}
    for x in pairs:
        transitions = Counter()
        for a, b in board.seams:
            if (a in x) == (b in x):
                transitions[x] += Fraction(1, len(board.seams))
                continue
            y = tuple(sorted(set(x).symmetric_difference((a, b))))
            delta = distances[y] - distances[x]
            accept = Fraction(1, 2)
            if biased and delta > 0:
                accept /= 2**delta
            transitions[y] += accept / len(board.seams)
            transitions[x] += (1 - accept) / len(board.seams)
        matrix[x] = transitions
    return matrix


def summarize_moves(board, pairs, distances, biased, readers):
    matrix = move_table(board, pairs, distances, biased)
    shells = sorted(set(distances.values()))
    ratio_for_step = {d: set() for d in (0, 1)}
    radial = {}
    weight = {x: Fraction(1, 2**(distances[x] - 1)) if biased else Fraction(1) for x in pairs}
    for x, row in matrix.items():
        if sum(row.values()) != 1:
            raise ValueError("incomplete movement table")
        histogram = {d: sum(p for y, p in row.items() if distances[y] == d) for d in shells}
        if radial.setdefault(distances[x], histogram) != histogram:
            raise ValueError("sector-distance process is not closed on this geometry")
        for y, p in row.items():
            if weight[x] * p != weight[y] * matrix[y][x]:
                raise ValueError("stationary weights fail the local reverse move")
            step = distances[y] - distances[x]
            if x != y and step >= 0:
                ratio_for_step[step].add(p / matrix[y][x])
    shell_weights = [sum(weight[x] for x in pairs if distances[x] == d) for d in shells]
    result = {"forward_over_reverse": {str(i): sorted(map(str, values))
                                       for i, values in ratio_for_step.items()},
              "invariant_shell_probabilities": [str(w / sum(shell_weights)) for w in shell_weights],
              "one_offer_by_initial_distance": {}}
    for d in shells:
        result["one_offer_by_initial_distance"][str(d)] = outcome_bank(list(radial[d].values()), readers)
    return result


def acquire():
    board = carrier.cell()
    pairs = list(combinations(range(board.n), 2))
    distances = separations(board)
    readers = [np.random.default_rng(seed) for seed in SEEDS]
    spectra = {}
    # Joint outcomes keep the edge relation (two/one/no occupied ends) and sign.
    for label, colour in (("trace", TRACE), ("traceless", OTHER)):
        contact_minus = compare(colour)
        spectra[label] = {}
        for d in sorted(set(distances.values())):
            laws = []
            for x in pairs:
                if distances[x] != d:
                    continue
                outcomes = [Fraction(0)] * 6
                for edge in board.seams:
                    common = len(set(edge).intersection(x))
                    minus = (Fraction(0), Fraction(1, 2), contact_minus)[common]
                    outcomes[2 * common] += (1 - minus) / len(board.seams)
                    outcomes[2 * common + 1] += minus / len(board.seams)
                laws.append(outcomes)
            if any(row != laws[0] for row in laws):
                raise ValueError("source reorientation changes the signed census")
            spectra[label][str(d)] = outcome_bank(laws[0], readers)
    # One randomly offered seam times the number of seams gives the expected
    # first-minus count for one test on each seam of a separately prepared copy.
    isolated = sum(Fraction(1, 2) for edge in board.seams if 0 in edge)
    connected_cost = {}
    for label, shells in spectra.items():
        connected_cost[label] = []
        for bank in shells.values():
            minus = sum(Fraction(p) for p in bank["probabilities"][1::2])
            connected_cost[label].append(str(len(board.seams) * minus - 2 * isolated))
    return {
        "law_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
        "initial_pairs_by_distance": [list(distances.values()).count(d) for d in sorted(set(distances.values()))],
        "seeds": list(SEEDS), "draws_per_station_and_bank": SHOTS,
        "first_sign_bins": ["blank/blank +", "blank/blank -", "mark/blank +", "mark/blank -",
                            "mark/mark +", "mark/mark -"],
        "first_sign_by_colour_and_distance": spectra,
        "single_mark_cost_in_meter_units": str(isolated),
        "minimum_pair_cost_minus_two_isolated_by_distance": connected_cost,
        "terminal_distance_bins": [1, 2, 3],
        "native": summarize_moves(board, pairs, distances, False, readers),
        "outward_half_acceptance": summarize_moves(board, pairs, distances, True, readers),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "results.json"
    output = json.dumps(acquire(), indent=1) + "\n"
    if args.check:
        if path.read_text() != output:
            raise SystemExit("mobile colour records differ")
        print("all 66 pair preparations and their reverse moves reproduce")
    else:
        path.write_text(output)


if __name__ == "__main__":
    main()
