"""Recover tagged colour pairs and compare their released electric work on Level 1."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import log
from pathlib import Path

import numpy as np

from ..released_field.complete_sphere import (
    MANIFESTS,
    Meter,
    enrollment,
    quadratics,
    require,
)
from ..released_field.hole_stars import quadratic, reference

HERE = Path(__file__).resolve().parent


def colour_records():
    # Integer arrays carry the numerators. Each denominator is checked explicitly.
    words = list(permutations(range(3)))
    eps = np.zeros((3, 3, 3), dtype=np.int64)
    for word in words:
        eps[word] = (-1) ** sum(a > b for a, b in combinations(word, 2))
    pair = eps.reshape(3, 9)
    i3 = np.eye(3, dtype=np.int64)
    require(np.array_equal(pair @ pair.T, 2 * i3), "Pair norm")
    swap = np.eye(9, dtype=np.int64).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    twice_odd = np.eye(9, dtype=np.int64) - swap
    require(np.array_equal(pair.T @ pair, twice_odd), "Odd pair spans conjugate colour")

    # Rows are the three extracted colours. Columns are three ordered surviving pairs.
    purification = np.kron(np.kron(pair, pair), pair)
    require(
        np.array_equal(purification @ purification.T, 8 * np.eye(27)),
        "Every extracted triple has identical marginal",
    )
    signed = eps.ravel() @ purification
    require(int(signed @ signed) == 48, "Heralded ray norm")
    born = Fraction(int(signed @ signed), 6 * 6**3)
    require(born == Fraction(1, 27), "Herald probability")
    source = signed.reshape((3,) * 6)
    for a, b in [(0, 1), (2, 3), (4, 5)]:
        require(np.array_equal(source.swapaxes(a, b), -source), "Local pair exchange")
    for a, b in combinations(range(3), 2):
        order = list(range(3))
        order[a], order[b] = order[b], order[a]
        require(
            np.array_equal(
                source.transpose([2 * j + k for j in order for k in (0, 1)]), -source
            ),
            "Exchange two whole pairs",
        )
    # For all traceless complex 3-by-3 generators T, the infinitesimal action
    # on the two retained stocks is -T transpose in the missing-colour frame.
    generators = []
    for a, b in permutations(range(3), 2):
        g = np.zeros((3, 3), dtype=np.int64)
        g[a, b] = 1
        generators.append(g)
    generators.extend([np.diag([1, -1, 0]), np.diag([0, 1, -1])])
    for g in generators:
        action = np.kron(g, i3) + np.kron(i3, g)
        require(np.array_equal(action @ pair.T, -pair.T @ g.T), "Conjugate generator")
        triple_action = (
            np.kron(np.kron(-g.T, i3), i3)
            + np.kron(np.kron(i3, -g.T), i3)
            + np.kron(np.kron(i3, i3), -g.T)
        )
        require(not np.any(triple_action @ eps.ravel()), "Surviving scalar")
    # Independently realized in place. Starting in the full six-stock mixture, three
    # odd filters project onto a 27-dimensional code, the alternating code onto rank 1.
    axes = np.arange(27).reshape(3, 3, 3)
    aux = np.eye(27, dtype=np.int64)
    six_projector = sum(int(eps[w]) * aux[axes.transpose(w).ravel()] for w in words)
    require(
        np.array_equal(six_projector, np.outer(eps.ravel(), eps.ravel())),
        "Signed permutations implement the in-place filter",
    )
    require(
        np.array_equal(
            purification.T @ six_projector @ purification, np.outer(signed, signed)
        ),
        "Identical accepted preparations",
    )

    # Logical A,B,C are three qutrits, either a tip per colour, or the three
    # isometric surviving pair records. B alone supplies the recovery channel.
    left, right = np.kron(twice_odd, i3), np.kron(i3, twice_odd)
    rho = right @ left @ right  # denominator 24
    target = eps.ravel()
    require(
        int(np.trace(rho)) == 24 and np.array_equal(rho @ target, 8 * target),
        "Recovered trace or coherent return",
    )
    objective = np.einsum(
        "aij,ckl,abcd->bijdkl", eps, eps, twice_odd.reshape(3, 3, 3, 3)
    ).reshape(27, 27)
    require(
        np.array_equal(objective, objective.T)
        and np.array_equal(objective @ objective, 4 * objective)
        and np.trace(objective) == 12,
        "Optimal CPTP upper bound from the Choi objective",
    )
    require(
        np.array_equal(
            np.trace(twice_odd.reshape(3, 3, 3, 3), axis1=1, axis2=3), 2 * i3
        ),
        "Trace-preserving reconstruction",
    )
    classical = {k: {word[:k] for word in words} for k in (0, 1, 2)}
    guess = {}
    for k, prefixes in classical.items():
        best = sum(
            max(sum(w[:k] == prefix and w[2] == c for w in words) for c in range(3))
            for prefix in prefixes
        )
        guess[str(k)] = str(Fraction(best, len(words)))
    pointer = {
        "unheralded_pass": "1/27",
        "heralded_pass": "1",
        "after_optimal_one_neighbour_recovery": "1/3",
        "trace_distance": "2/3",
        "dephased_pass": "1/6",
        "identical_colour_control": "0",
        "classical_erased_colour_guess_by_number_of_other_records": guess,
        "binary_reference_log_odds_nats": round(log(26), 12),
        "binary_modular_contrast_after_erasure_nats": round(2 * log(26) / 3, 12),
        "full_unheralded_log_generator_contrast": 0,
    }
    return {
        "tagged_star_cut_raw_thirds": {"weak_retained": -1, "weak_removed": 2},
        "local_odd_dimension": 3,
        "colour_generators_verified": 8,
        "pair_centre_phase_in_native_fundamental_orientation": "exp(4*pi*i/3)",
        "surviving_three_pair_singlet_conditional": "1",
        "herald_on_three_extracted_tips": str(born),
        "odd_filter_all_three_from_six_mixed_tips": "1/27",
        "in_place_singlet_conditional_on_odd_filters": "1/27",
        "in_place_both_filters_from_six_mixed_tips": "1/729",
        "pointer": pointer,
    }


def touches(graph, a, b):
    return any(y in graph[x] for x in a for y in b)


def contact_count(graph, groups):
    return sum(
        touches(graph, groups[i], groups[j]) for i, j in combinations(range(3), 2)
    )


def placements(graph, centres, nweak, apertures_only=False):
    changes, envelope, material, apertures = [], [], [], []
    for triple in combinations(centres, 3):
        tips = [sorted(graph[c]) for c in triple]
        shells = [set(t) | {c} for t, c in zip(tips, triple, strict=True)]
        shell_contacts = contact_count(graph, shells)
        for removed in product(*tips):
            for plus in combinations(triple, nweak):
                remaining = [
                    shell - {missing} - set(plus)
                    for shell, missing in zip(shells, removed, strict=True)
                ]
                charges = [
                    len(g - set(triple)) - 3 * len(g & set(triple)) for g in remaining
                ]
                require(
                    sorted(charges) == [-1] * (3 - nweak) + [2] * nweak,
                    "Same prepared local fractional charges",
                )
                changes.append((*removed, *plus))
                if apertures_only:
                    apertures.append(
                        contact_count(
                            graph,
                            [g | {c} for g, c in zip(remaining, triple, strict=True)],
                        )
                    )
                else:
                    envelope.append(shell_contacts)
                    material.append(contact_count(graph, remaining))
    if apertures_only:
        return np.array(changes), {"pair_and_common_observer": np.array(apertures)}
    return np.array(changes), {
        "star_envelopes": np.array(envelope),
        "remaining_material": np.array(material),
    }


def run_electric(graph, m, reverse, apertures_only=False):
    centres, tips, _ = reference(graph, reverse)
    vacant = sorted(set(graph) - set(centres) - set(tips))
    reports = {}
    for nweak in (1, 2):
        change, contacts = placements(
            graph, centres, nweak, apertures_only=apertures_only
        )
        amounts = [-1] * 3 + [3] * nweak
        base = quadratics(m.rounded, change, amounts)
        summaries = {}
        for spectator in [None] if nweak == 1 else vacant:
            rounded = base.copy()
            q = amounts.copy()
            if spectator is not None:
                q.append(-3)
                rounded += 9 * m.rounded[spectator, spectator]
                for i, charge in enumerate(amounts):
                    rounded -= 6 * charge * m.rounded[change[:, i], spectator]
            bound = sum(map(abs, q)) ** 2  # twice the largest rounding error
            witness = {}
            for label, links in contacts.items():
                arms = {}
                for arm, mask in (("joined", links >= 2), ("separated", links < 2)):
                    selected = np.flatnonzero(mask)
                    require(len(selected) > 0, "Both arms must be populated")
                    low = int(rounded[selected].min())
                    vals = []
                    for idx in selected[rounded[selected] <= low + bound]:
                        nodes = tuple(map(int, change[idx]))
                        sites = (*nodes,) if spectator is None else (*nodes, spectator)
                        val = quadratic(m, sites, q)
                        vals.append((val, nodes))
                    difference_field, nodes = min(vals)
                    actual = (
                        Fraction(len(centres), 6)
                        - Fraction(nweak, 3)
                        + difference_field
                    )
                    colour = tuple(sorted(set(tips) - set(nodes[:3])))
                    weak = set(centres) - set(nodes[3:])
                    if spectator is not None:
                        weak.add(spectator)
                    require(
                        m.work((colour, tuple(sorted(weak)))) == actual,
                        "Absolute electric work",
                    )
                    parents = [
                        next(c for c in centres if i in graph[c]) for i in nodes[:3]
                    ]
                    arms[arm] = {
                        "placements": len(selected),
                        "mothers": parents,
                        "missing_colours": nodes[:3],
                        "missing_weaks": nodes[3:],
                        "absolute_work": str(actual),
                    }
                gap = Fraction(arms["separated"]["absolute_work"]) - Fraction(
                    arms["joined"]["absolute_work"]
                )
                witness[label] = {
                    **arms,
                    "separation_margin": str(gap),
                    "decimal": round(float(gap), 10),
                }
            summaries["neutral" if spectator is None else str(spectator)] = witness
        reports["neutral" if nweak == 1 else "charged_by_external_lower"] = summaries
    return {"centres": centres, "vacant_spectators": vacant, "comparisons": reports}


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "owners": len(graph),
        "enrolled_seams": len(graph.edges),
        "colour_and_recovery": colour_records(),
        "packings": {
            "increasing": run_electric(graph, m, False),
            "decreasing": run_electric(graph, m, True),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Readings changed")
    for order, block in result["packings"].items():
        for kind, all_arms in block["comparisons"].items():
            for criterion in ("star_envelopes", "remaining_material"):
                gaps = [arm[criterion]["decimal"] for arm in all_arms.values()]
                print(order, kind, criterion, len(gaps), min(gaps), max(gaps))
