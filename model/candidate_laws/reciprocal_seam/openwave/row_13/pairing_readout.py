"""Identify the resolvable information in a six-colour singlet at a single occupied owner."""

import argparse
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

import sympy as sp

from ..receipts import matches
from . import tagged_composites
from .tagged_composites import pairings, require, singlet


HERE = Path(__file__).resolve().parent


def frame():
    # A singlet has zero Cartan weights. Its nonzero basis words must have two of every colour.
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    positions = {word: i for i, word in enumerate(words)}
    matchings = tuple(pairings(tuple(range(6))))
    columns = sp.zeros(len(words), len(matchings))
    for j, matching in enumerate(matchings):
        for word, amp in singlet(matching).items():
            columns[positions[word], j] = amp
    # Construct the common nullspace of all six off-diagonal total colour generators,
    # retaining the directed output word. Each column receives identical local changes coherently.
    coefficients = {}
    for j, word in enumerate(words):
        for site, old in enumerate(word):
            for new in (1, 2, 3):
                if old == new:
                    continue
                out = word[:site] + (new,) + word[site + 1 :]
                coefficients.setdefault((old, new, out), {})[j] = 1
    matrix = sp.MutableSparseMatrix(len(coefficients), len(words), {})
    for i, terms in enumerate(coefficients.values()):
        for j, value in terms.items():
            matrix[i, j] = value
    require(not any(matrix * columns), "A matching contains total colour")
    # The integer matrix rank modulo a prime lower-bounds the rational rank.
    domain = sp.polys.matrices.DomainMatrix.from_Matrix(matrix).convert_to(sp.GF(101))
    rank = domain.rank()
    gram = columns.T * columns
    require(
        gram.rank() == 5 and len(words) - rank == 5 and gram * gram == 144 * gram,
        "The pair readouts do not form the complete singlet frame",
    )
    require(all(g == 48 for g in gram.diagonal()), "The pairing readouts have unequal norm")
    return matchings, gram, rank


def report():
    matching, gram, rank = frame()
    confusion = [
        [str(Fraction(int(gram[i, j]) ** 2, 3 * 48**2)) for j in range(len(matching))]
        for i in range(len(matching))
    ]
    require(all(sum(map(Fraction, row)) == 1 for row in confusion), "Missing pairing guess outcome")
    # A single colour/occupation label commutes with total colour when read as colour vs weak.
    # An owner with all stocks can run a uniformly chosen pair parity test after this outcome.
    source = tagged_composites.report()
    bounds = {}
    for name in ("uud", "udd"):
        case = source[name]
        bounds[name] = {
            aperture: str(Fraction(case[key]) / 5)
            for aperture, key in (
                ("three_cells", "connected_at_every_exposure_at_least"),
                ("all_source_gateways", "connected_with_exterior_at_least"),
            )
        }
    return {
        "balanced_colour_basis": 90,
        "generator_rank_lower_mod_101": rank,
        "singlet_dimension": 5,
        "distinct_pairings": len(matching),
        "uniform_odd_pair_test_on_any_singlet": "1/5",
        "whole_stock_trial_joint_single_owner_and_three_tag_floors": bounds,
        "maximum_equal_prior_source_pairing_identification": "1/3",
        "matching_order": [[list(pair) for pair in m] for m in matching],
        "optimal_identification_conditional_probabilities": confusion,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(
            matches(HERE / "pairing-readout.json", result),
            "Different singlet discrimination or receiver bound",
        )
        print("Verified the all-exposure three-tag reading and optimal source-pairing discrimination.")
    else:
        print(json.dumps(result, indent=2))
