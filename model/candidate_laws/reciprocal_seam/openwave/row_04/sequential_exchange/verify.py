"""Check the two-read Collider receipt by exact density-matrix propagation."""

import argparse
import hashlib
import json
from collections import defaultdict
from itertools import accumulate
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from ..flux_phase import gauss_residual, joint_sign_effects


HERE = Path(__file__).resolve().parent
ID = sp.eye(4)
SITE = [ID[:, j] * ID[:, j].H for j in range(4)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source_chart(left, right):
    """Tree Gauss constraints uniquely fix all fluxes for each stock address."""
    opening = (WEAK_UP, left, right, WEAK_UP)
    words = []
    for address in range(4):
        stocks = tuple(WEAK_DOWN if j == address else WEAK_UP for j in range(4))
        charge_change = [CHARGE_THIRDS[y] - CHARGE_THIRDS[x] for x, y in zip(opening, stocks)]
        require(sum(charge_change) == 0, "Unbalanced four-owner chart")
        words.append((stocks, tuple(accumulate(charge_change))[:3]))
    columns = defaultdict(lambda: sp.zeros(4, 1))
    for term in repair_terms(left, right):
        word = ((WEAK_UP, term.left, term.right, WEAK_UP), (0, term.flux, 0))
        columns[term.collar][words.index(word)] += term.amplitude
    contrast = 2 if left == DOUBLE else -2
    require(set(columns) == {(0, contrast), (1, contrast)}, "Unexpected birth record")
    return words, columns


def exchange(words, edge):
    matrix = sp.zeros(4)
    for col, (stocks, fluxes) in enumerate(words):
        term = swap_term(stocks[edge], stocks[edge + 1], fluxes[edge])
        out_stocks, out_fluxes = list(stocks), list(fluxes)
        out_stocks[edge:edge + 2] = [term.left, term.right]
        out_fluxes[edge] = term.flux
        row = words.index((tuple(out_stocks), tuple(out_fluxes)))
        matrix[row, col] = term.amplitude
    require(matrix.H == matrix and matrix**2 == ID, "Dressed exchange is not an involution")
    return matrix


def pulse(swap):
    """Declared coherent half exposure on the native even and odd sectors."""
    return ((ID + swap) + sp.I * (ID - swap)) / 2


def route_and_masks(words, left, right):
    exterior_l, middle, exterior_r = [exchange(words, j) for j in range(3)]
    split = pulse(exterior_l) * pulse(exterior_r)
    route = (exterior_l * middle * exterior_l * split.H * middle * split).applyfunc(sp.simplify)
    require(route.H * route == ID, "Four-site word is not unitary")
    # The router assigns the right half to odd and the left half to even.
    flux_groups = defaultdict(list)
    for i, (_, fluxes) in enumerate(words):
        flux_groups[fluxes[1]].append(SITE[i])
    require(len(flux_groups) == 2, "Middle seam failed to distinguish two halves")
    grouped_sites = [flux_groups[words[i][1][1]] for i in (2, 0)]
    coarse = [sum(group, sp.zeros(4)) for group in grouped_sites]

    # Independently match the measured effect to the registered X and Y sign effects.
    residual = gauss_residual((left, right, 0), CHARGE_THIRDS)
    sector, effects = joint_sign_effects(residual, CHARGE_THIRDS)
    indices = [sector.index((stocks[1], stocks[2], flux[1])) for stocks, flux in words[1:3]]
    input_basis = ID[:, 1:3]
    odd_branch = route.H * coarse[0] * route * input_basis
    for axis in ("X", "Y"):
        registered = effects[axis]["opposite"].extract(indices, indices)
        require(odd_branch == input_basis * registered,
                f"Decoded odd branch differs from the joint {axis} projection")
    even_branch = route.H * coarse[1] * route * input_basis
    require(even_branch == input_basis - odd_branch, "Incomplete decoded instrument")
    return route, grouped_sites, coarse


def probabilities(density, route, groups, coarse):
    """Read, unroute, intervene on original A, reroute and read the same flux."""
    routed = route * density * route.H
    flip = ID - 2 * SITE[1]
    result = {}
    for meter in ("seam", "resolved_stock"):
        rows = {move: [] for move in ("idle", "reverse", "erase_order")}
        for sign, sites in enumerate(groups):
            if meter == "seam":
                record = coarse[sign] * routed * coarse[sign]
            else:
                record = sum((site * routed * site for site in sites), sp.zeros(4))
            decoded = route.H * record * route
            reversed_phase = flip * decoded * flip
            # Reading and forgetting the original left stock removes its cross terms.
            stages = {"idle": decoded, "reverse": reversed_phase,
                      "erase_order": (decoded + reversed_phase) / 2}
            for move, stage in stages.items():
                rerouted = route * stage * route.H
                pair = [sp.trace(aperture * rerouted) for aperture in coarse]
                require(sum(pair) == sp.trace(record), "First marginal changed")
                rows[move].extend(pair)
        for row in rows.values():
            require(sum(row) == 1 and all(p >= 0 for p in row), "Invalid joint probability")
        result[meter] = rows
    return result


def verify(receipt):
    require(receipt["joint_order"] == ["odd/odd", "odd/even", "even/odd", "even/even"],
            "Reported outcome order changed")
    protocol_hash = hashlib.sha256((HERE / "protocol.json").read_bytes()).hexdigest()
    require(receipt["protocol_sha256"] == protocol_hash, "Receipt and protocol differ")
    arms = receipt["arms"]
    openings = {"double_left": (DOUBLE, VACANT), "double_right": (VACANT, DOUBLE)}
    require(arms.keys() == openings.keys(), "Missing or additional orientation")
    flip = ID - 2 * SITE[1]
    panels = 0
    for orientation, (left, right) in openings.items():
        words, columns = source_chart(left, right)
        route, groups, coarse = route_and_masks(words, left, right)
        for collar, vector in columns.items():
            birth = vector * vector.H
            require(sp.trace(birth) == sp.Rational(1, 2), "Unexpected collar probability")
            birth *= 2
            preparations = {
                "birth": birth, "reversed": flip * birth * flip, "resolved_order": SITE[2],
                "dephased": (birth + flip * birth * flip) / 2,
            }
            require(arms[orientation].keys() == preparations.keys(), "Wrong preparation menu")
            for name, density in preparations.items():
                readings = arms[orientation][name]
                expected = probabilities(density, route, groups, coarse)
                require(readings.keys() == expected.keys(), "Wrong first-meter menu")
                for meter, rows in expected.items():
                    require(readings[meter].keys() == rows.keys(), "Wrong between-read menu")
                    for move, row in rows.items():
                        received = readings[meter][move]
                        require(isinstance(received, list) and len(received) == 4
                                and all(type(p) in (float, int) for p in received),
                                "Expected four reported joint probabilities")
                        require([sp.Rational(str(p)) for p in received] == row,
                                f"Wrong {orientation}/{collar}/{name}/{meter}/{move} joint probabilities")
                        panels += 1
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=HERE / "receipt.json")
    args = parser.parse_args()
    count = verify(json.loads(args.receipt.read_text()))
    print(f"Verified {count} collar-conditioned two-read comparisons against the Collider receipt.")


if __name__ == "__main__":
    main()
