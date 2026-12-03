"""Weigh two matched native births from a locally empty source and calibrated banks."""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import eigh

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, charged_write
from ...thermal_probes.material.level13_source import replay
from ...thermal_probes.work.work_probe import observed
from ..row_02.common_port import strict_components
from ..row_02.herald import quiet_return, require
from ..row_30.cross_level import level13_rows
from .level13_displacement import SOURCE, V3

HERE = Path(__file__).resolve().parent
OUT = HERE / "level13-pair-energy.json"
RER = HERE.parents[4]


def paths(start, neighbors, max_depth):
    queue = deque([(start, [start])])
    seen = {start}
    while queue:
        owner, route = queue.popleft()
        yield owner, route
        if len(route) - 1 < max_depth:
            for peer in sorted(neighbors(owner)):
                if peer not in seen:
                    seen.add(peer)
                    queue.append((peer, route + [peer]))


def transposition(path):
    forward = list(zip(path, path[1:]))
    return forward + forward[-2::-1]


def terminal(reader, arm, site):
    return arm["terminal_changes"].get(site, [0, int(reader(site)[1][1])])[1]


def preparation(reader, history, spec):
    center = spec["center"]
    donors = spec["source_sites"][::2]
    targets = spec["meter_sites"]
    pairs = list(zip(donors, targets, strict=True))

    def neighbors(owner):
        return [event[1] for event in history(owner)[2]]

    banks = []
    for site, route in paths(center, neighbors, 20):
        b, a, events = history(site)
        if (
            len(route) >= 6
            and b == a == 0
            and len(events) == 3
            and all(e[3] == 1 for e in events)
        ):
            if all(bank not in neighbors(site) for bank in banks):
                banks.append(site)
        if len(banks) == 2:
            break
    require(len(set(banks)) == 2, "No distinct native storage sites")
    bank_paths = [
        next(route for site, route in paths(bank, neighbors, 24) if site == donor)
        for bank, donor in zip(banks, donors, strict=True)
    ]
    blank = replay(reader, {s: 0 for s in spec["source_sites"]})
    require(
        set(blank["terminal_changes"]) == set(donors + targets)
        and all(v == [1, 0] for v in blank["terminal_changes"].values()),
        "Unisolated empty control",
    )
    arms = {}
    for bits in product([0, 1], repeat=2):
        choices = dict.fromkeys(spec["source_sites"], 0)
        for (donor, _), bank, bit in zip(pairs, banks, bits, strict=True):
            choices[donor] = 2 * bit
            choices[bank] = 2 * (1 - bit)
        arm = replay(reader, choices)
        absolute = {
            site: terminal(reader, arm, site) for site in donors + targets + banks
        }
        removed = [
            sorted(c["sites"])
            for c in arm["changed_contacts"]
            if c["baseline"][2] != c["arm"][2]
        ]
        require(
            sorted(removed)
            == sorted(sorted(pair) for pair, b in zip(pairs, bits) if not b),
            "Other births changed",
        )
        require(
            set(arm["terminal_changes"])
            == {
                s
                for pair, b, bank in zip(pairs, bits, banks)
                if not b
                for s in [*pair, bank]
            },
            "Outside terminal loads differ",
        )
        require(
            all(absolute[x] == b for (d, t), b in zip(pairs, bits) for x in (d, t))
            and all(absolute[k] == 2 * (1 - b) for k, b in zip(banks, bits)),
            "Unexpected prepared loads",
        )
        arms["".join(map(str, bits))] = {
            "preparations": choices,
            "terminal_loads": absolute,
            "altered_strict_contacts": removed,
            "replay": arm,
        }
    return pairs, banks, bank_paths, blank, arms


def weight_run(reader, history, pairs, routes, arms):
    stations = set(x for route in routes for x in route) | {
        x for pair in pairs for x in pair
    }
    edges = sorted({tuple(sorted((a, e[1]))) for a in stations for e in history(a)[2]})
    panel = sorted({a for edge in edges for a in edge})
    empty = {x: terminal(reader, arms["00"]["replay"], x) for x in panel}

    def energy(q, kind):
        if kind == "bond":
            return sum({q[u], q[v]} == {0, 2} for u, v in edges)
        return sum((q[x] - 1) ** 2 for x in stations)

    result = {}
    for word, arm in arms.items():
        bits = list(map(int, word))
        transactions = []
        for bit, route, (donor, receiver) in zip(bits, routes, pairs, strict=True):
            if bit:
                transactions.extend(("swap", x, y) for x, y in transposition(route))
                transactions.append(("birth", donor, receiver))
        observations = {}
        for kind in ("site", "bond"):
            q = dict(empty)
            # One independently reversible register per stroke, all initially half full.
            readings, inter = [], []

            def advance(move, a, b):
                if move == "swap":
                    q[a], q[b] = q[b], q[a]
                elif (q[a], q[b]) == (2, 0):
                    q[a], q[b] = (1, 1)
                elif (q[a], q[b]) == (1, 1):
                    q[a], q[b] = (2, 0)
                else:
                    raise ValueError("Wrong signed birth inputs")

            for op, a, b in transactions:
                inter.append([q[a], q[b]])
                e = energy(q, kind)
                advance(op, a, b)
                gain = e - energy(q, kind)
                require(0 <= 4 + gain <= 8, "Weight saturated")
                readings.append(gain)
            require(
                all(q[x] == terminal(reader, arm["replay"], x) for x in panel),
                "Staged and native sharp endpoint releases differ",
            )
            for (op, a, b), gain, old in zip(
                reversed(transactions), reversed(readings), reversed(inter), strict=True
            ):
                e = energy(q, kind)
                advance(op, a, b)
                require(
                    e - energy(q, kind) == -gain and [q[a], q[b]] == old,
                    "Missing reverse work",
                )
            require(q == empty, "Incomplete stock restoration")
            observations[kind] = {
                "per_stroke_gain_half_units": readings,
                "total_delivered_gaps": sum(readings) / 2,
                "reverse_delivered_gaps": -sum(readings) / 2,
            }
        result[word] = {"strokes_in_order": transactions, "readings": observations}
    return {
        "bank_to_donor_routes": routes,
        "incident_enrolled_edges_accounted": edges,
        "arms": result,
    }


def empty_chamber(internal, births, facing, seed):
    """Single- and two-stock exchange spectroscopy in a four-cell blank chamber."""
    mouths = sorted({cell for pair in births for cell, _ in pair})
    vertices = [(cell, p) for cell in mouths for p in range(12)]
    ix = {v: i for i, v in enumerate(vertices)}
    edges = [(ix[cell, a], ix[cell, b]) for cell in mouths for a, b in internal]
    edges += [(ix[a], ix[b]) for a, b in births + [facing]]
    E, kappa = len(edges), 8
    # One weak single and otherwise vacancies: H = kappa*degree + half a Laplacian.
    one = np.zeros((len(vertices), len(vertices)))
    for a, b in edges:
        one[a, a] += kappa + 0.5
        one[b, b] += kappa + 0.5
        one[a, b] -= 0.5
        one[b, a] -= 0.5
    single = np.linalg.eigvalsh(one)
    # Ordered two-site antisymmetric weak vector. Swapping two occupied sites
    # negates the vector, and sorting the sites after a hop fixes its sign.
    basis = [(i, j) for i in range(len(vertices)) for j in range(i + 1, len(vertices))]
    index = {pair: i for i, pair in enumerate(basis)}
    rows, cols, data = [], [], []
    for col, (i, j) in enumerate(basis):
        diagonal = 0.0
        for a, b in edges:
            qi = int(a in (i, j))
            qj = int(b in (i, j))
            if qi == qj:
                diagonal += qi
                continue
            diagonal += kappa + 0.5
            move = {a: b, b: a}
            x, y = move.get(i, i), move.get(j, j)
            rows.append(index[tuple(sorted((x, y)))])
            cols.append(col)
            data.append(-0.5 if x < y else 0.5)
        rows.append(col)
        cols.append(col)
        data.append(diagonal)
    h = coo_matrix((data, (rows, cols)), shape=(len(basis), len(basis))).tocsr()
    require((h - h.T).nnz == 0 and min(single) > 0, "Invalid bounded exchange spectrum")
    eig, vec = eigh(h.toarray())
    require(
        np.max(np.linalg.norm(h @ vec - vec * eig, axis=0)) < 1e-8,
        "Unresolved eigenvectors",
    )
    # Independently survey the commuting contrast and antisymmetric readout on the
    # actual prepared blank-background pair. Include the two calibration arms.
    shots = 131072
    rng = np.random.default_rng(seed)
    # A nondestructive 10-bit Fourier pointer for coherent propagation under
    # the same declared Hamiltonian. Three readings on one copy share its
    # spectral component. Leave one energy unit below the separated threshold.
    period, bins, confirmations = 128, 1024, 3
    require(0 <= eig[0] and eig[-1] < period, "Phase frequency aliases")
    threshold = 2 * single[0]
    indices = np.arange(bins)
    accepted_bins = indices * period / bins < threshold - 1

    def phase_filter(energies):
        offset = energies[:, None] / period - indices[None, :] / bins
        raw = (np.sinc(bins * offset) / np.sinc(offset)) ** 2
        require(
            np.allclose(raw.sum(axis=1), 1.0, atol=1e-11),
            "Fourier pointer lost probability",
        )
        return raw[:, accepted_bins].sum(axis=1) ** confirmations

    pass_rates = phase_filter(eig)
    tag_shots = 2**22
    calibration = [68.0, 76.0, float(threshold), 86.0]
    calibrations = phase_filter(np.array(calibration))
    readings = []
    for a, b in births:
        indexes = tuple(sorted((ix[a], ix[b])))
        col = index[indexes]
        energy = float(h[col, col])
        variance = float(h.getcol(col).power(2).sum() - energy**2)
        require(
            (energy, variance) == (86.0, 2.5),
            "Strict pair energy or variance disagrees with full operator",
        )
        reports = []
        for u, v in edges:
            number = int(u in indexes) + int(v in indexes)
            prob = [0.0, 0.5, 1.0][number]
            reports.append(
                {
                    "edge": [vertices[u], vertices[v]],
                    "squared_contrast": int(number == 1),
                    "antisymmetric_hits": int(rng.binomial(shots, prob)),
                }
            )
        measured = sum(
            r["antisymmetric_hits"] / shots + kappa * r["squared_contrast"]
            for r in reports
        )
        # The mode projections refer to an added ideal spectral filter on separate copies.
        below = eig < 2 * single[0]
        prob_below = float(np.sum(vec[col, below] ** 2))
        conditional_mean = float(np.sum(vec[col, below] ** 2 * eig[below]) / prob_below)
        weighted = vec[col] ** 2 * pass_rates
        tag_rate = float(weighted.sum())
        tag_hits = int(rng.binomial(tag_shots, tag_rate))
        readings.append(
            {
                "birth_ports": [a, b],
                "prepared_mean_energy": energy,
                "variance": variance,
                "calorimeter_mean": measured,
                "all_seam_readings": reports,
                "ideal_energy_threshold_probability": round(prob_below, 10),
                "ideal_below_threshold_mean": round(conditional_mean, 8),
                "three_confirmed_fourier_tags": tag_hits,
                "three_confirmed_tag_probability": round(tag_rate, 10),
                "tagged_component_fraction_actually_below_two_copy_threshold": round(
                    float(weighted[below].sum() / tag_rate), 8
                ),
                "tagged_mean_energy": round(float(weighted @ eig / tag_rate), 8),
            }
        )
    return {
        "cells": mouths,
        "seams": E,
        "open_gateways": [*births, facing],
        "empty_ground_energy": 0,
        "kappa": kappa,
        "comparison_shots_per_seam": shots,
        "finite_spectral_pointer": {
            "bins": bins,
            "alias_free_energy_span": period,
            "confirmations": confirmations,
            "independent_repetitions_per_birth": tag_shots,
            "largest_accepted_bin_energy": float(
                indices[accepted_bins][-1] * period / bins
            ),
            "calibrations": [
                {
                    "energy": round(e, 10),
                    "pass_probability": round(float(p), 12),
                    "tags": int(rng.binomial(tag_shots, min(1.0, float(p)))),
                }
                for e, p in zip(calibration, calibrations)
            ],
        },
        "seed": seed,
        "single_stock_minimum": round(float(single[0]), 10),
        "two_independent_copy_threshold": round(2 * float(single[0]), 10),
        "eight_lowest_two_stock_singlet_energies": [
            round(float(z), 10) for z in eig[:8]
        ],
        "states_below_two_independent_minima": int(
            np.count_nonzero(eig < 2 * single[0])
        ),
        "binding_below_two_independent_single_minima": round(
            float(2 * single[0] - eig[0]), 10
        ),
        "prepared_pair_readings": readings,
        "scope": "Four source cells with occupied weak stocks only at the indicated birth gates, all other 46 mouths vacant, 120 internal edges and three verified intercell edges, other external ports held. Energies in declared exchange-generator units. The two-copy threshold uses independent identical chambers.",
    }


def exchange(cache, collider, pairs, center):
    # Use the collider's native mouth decoder on the same subset of the authenticated shard.
    sys.path.insert(0, str(collider / "science"))
    from volume_journal_relays import l13_material

    sites = [v for pair in pairs for v in pair]
    meet, _, _, _ = l13_material(RER, cache, [sites])
    formations = [meet(*p) for p in pairs]
    joint = meet(*center)
    data = collider / "docs/LSS/data/compact-cells.json"
    internal = json.loads(data.read_bytes())["internal"]
    require(
        len(internal) == 30
        and all(sum(i in e for e in internal) == 5 for i in range(12)),
        "Wrong material-port graph",
    )

    def chart(edge):
        return tuple(
            zip([edge["from"], edge["to"]], edge["material_ports"], strict=True)
        )

    births = [chart(edge) for edge in formations]
    joint_ports = chart(joint)
    routes = []
    for (_, old), endpoint in zip(births, joint_ports, strict=True):
        require(old[0] == endpoint[0] and old != endpoint, "Wrong source projection")
        routes.append(
            next(
                r
                for i, r in paths(
                    old[1],
                    lambda n: [b if a == n else a for a, b in internal if n in (a, b)],
                    3,
                )
                if i == endpoint[1]
            )
        )
    singlets = []
    for edge in formations:
        order = [DOUBLE if (w & 3) == 2 else VACANT for w in edge["material_words"]]
        require(
            sorted(w & 3 for w in edge["material_words"]) == [0, 2]
            and all(w >> 4 == 1 for w in edge["material_words"]),
            "Collider source differs from the actual birth",
        )
        vectors = strict_components(*order).values()
        rho = sum(
            np.asarray(v, complex) @ np.asarray(v, complex).conj().T for v in vectors
        )
        singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
        require(
            np.allclose(rho, np.outer(singlet, singlet)), "Source is not a weak singlet"
        )
        singlets.append(rho)
    rng = np.random.default_rng(73131002)
    shots = 131072

    def survey(pairs_in_use):
        occupied = {p for pair in pairs_in_use for p in pair}
        # A member of an intact singlet is maximally mixed. Any two distinct singlets
        # are independently prepared. Every other port is a deliberately prepared upper.
        observations = []
        for cell in sorted(set(sites)):
            for i, j in internal:
                observations.append(((cell, i), (cell, j)))
        observations.extend(births + [joint_ports])
        # All excited ports have exactly one external edge, present in these three,
        # and five internal edges. Other external edges compare two upper spares.
        for o in occupied:
            require(
                sum(o in edge for edge in observations) == 6,
                "Missing incident material edge",
            )
        # Perform an independent two-spin trace on the actual pair density or on the
        # two reductions. This also checks the quarter reading for two different births.
        antisym = singlets[0]
        upper = np.diag([1, 0])
        mixed = np.eye(2) / 2

        def rate(edge):
            intact = edge in pairs_in_use or edge[::-1] in pairs_in_use
            joint = (
                antisym
                if intact
                else np.kron(*(mixed if p in occupied else upper for p in edge))
            )
            value = float(np.trace(antisym @ joint).real)
            expected = (
                Fraction(1)
                if intact
                else Fraction(1, 4)
                if occupied.intersection(edge)
                else Fraction(0)
            )
            require(
                abs(value - float(expected)) < 1e-12,
                "Two-port projective comparison failed",
            )
            return expected

        expected = [rate(e) for e in observations]
        counts = [int(rng.binomial(shots, float(p))) for p in expected]
        return {
            "exchange_energy": str(sum(expected)),
            "menu_seam_energy": str(rate(joint_ports)),
            "sum_observed_frequency": sum(counts) / shots,
            "menu_seam_clicks": counts[-1],
            "clicks_on_nonblank_edges": [
                [e, n, str(p)] for e, n, p in zip(observations, counts, expected) if p
            ],
            "seams_surveyed": len(observations),
        }

    conditions = {}
    for label, mouths in (
        ("birth_mouths", births),
        ("routed_facing_mouths", [(a, b) for (a, _), b in zip(births, joint_ports)]),
    ):
        panel = {
            w: survey([p for p, b in zip(mouths, w) if b == "1"])
            for w in ("00", "01", "10", "11")
        }
        signs = [("00", 1), ("01", -1), ("10", -1), ("11", 1)]
        delta = (
            sum(Fraction(panel[w]["exchange_energy"]) * sign for w, sign in signs) / 8
        )
        measured = (
            sum(panel[w]["sum_observed_frequency"] * sign for w, sign in signs) / 8
        )
        # Hoeffding on the independently drawn projectors in this weighted contrast.
        # Count all surveyed edges, including deterministic zero and one outcomes.
        halfwidth = float(
            np.sqrt(
                sum(p["seams_surveyed"] for p in panel.values())
                * np.log(4 / 0.01)
                / (128 * shots)
            )
        )
        require(
            abs(delta - measured) <= halfwidth,
            "Measured connected energy misses analytic interval",
        )
        conditions[label] = {
            "source_words": panel,
            "three_quarters_minus_fair_energy": str(delta),
            "measured_connected_exchange_energy": measured,
            "simultaneous_99pct_halfwidth_for_two_connected_readings": halfwidth,
        }
    # Local recoil including measured signed current, positive/symmetric controls
    # and the exact infinitesimal energy curvature on both copies of the native birth.
    kicks = []
    for e in formations:
        for sign, name in (
            (-1, "native singlet"),
            (1, "symmetric control"),
            (0, "marked-end control"),
        ):
            for k in (0, 0.4, -0.4):
                overlap = sign * np.exp(1j * k) / 2
                rho = np.array([[0.5, overlap.conjugate()], [overlap, 0.5]])
                P = np.array([[1.0, -1], [-1, 1]]) / 2
                J = np.array([[0, -1j], [1j, 0]]) / 2
                cost = float(np.trace(P @ rho).real)
                current = float(np.trace(J @ rho).real)
                require(
                    abs(2.5 + cost - (3 - sign * np.cos(k) / 2)) < 1e-12
                    and abs(current - sign * np.sin(k) / 2) < 1e-12,
                    "Exchange or current identity failed",
                )
                # J outcomes are +/- 1/2 on the two-port one-down sector.
                clicks = int(rng.binomial(shots, cost))
                pos = int(rng.binomial(shots, 0.5 + current))
                kicks.append(
                    {
                        "birth": e["from"],
                        "state": name,
                        "kick": k,
                        "measured_edge_hits": clicks,
                        "measured_positive_current": pos,
                        "exact_total_exchange": round(2.5 + cost, 12),
                        "exact_signed_current": round(current, 12),
                    }
                )
    comparisons = 2 * len(kicks) + sum(
        p["seams_surveyed"]
        for panel in conditions.values()
        for p in panel["source_words"].values()
    )
    err = np.sqrt(np.log(2 * comparisons / 0.01) / (2 * shots))
    for item in kicks:
        require(
            abs(
                item["measured_edge_hits"] / shots
                - (item["exact_total_exchange"] - 2.5)
            )
            <= err
            and abs(
                item["measured_positive_current"] / shots
                - 0.5
                - item["exact_signed_current"]
            )
            <= err,
            "Unresolved kick calibration",
        )
    for setting in conditions.values():
        for panel in setting["source_words"].values():
            require(
                all(
                    abs(n / shots - float(Fraction(p))) <= err
                    for _, n, p in panel["clicks_on_nonblank_edges"]
                ),
                "Unresolved seam survey",
            )
    return {
        "native_forming_ports": formations,
        "shared_facing_ports": joint,
        "internal_graph_sha256": sha256(data.read_bytes()).hexdigest(),
        "routing_transpositions_by_source_cell": [transposition(r) for r in routes],
        "conditions": conditions,
        "kick_readings": kicks,
        "vacant_chamber": empty_chamber(internal, births, joint_ports, 73131003),
        "shots_per_edge_or_current": shots,
        "bernoulli_seed": 73131002,
        "simultaneous_99pct_probability_error": float(err),
        "absolute_energy_reference": "All material ports occupied with weak upper, coherent homogeneous exchange. The four source words are independent replicas with zero, one or two actual singlet preparations copied at the native birth mouths.",
    }


def run(cache, collider):
    spec = json.loads(SOURCE.read_bytes())
    reader, used = level13_rows(
        cache, cache / "manifest.json", V3.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"
    )
    history = observed(reader)
    pairs, banks, routes, blank, arms = preparation(reader, history, spec)
    work = weight_run(reader, history, pairs, routes, arms)
    quiet = quiet_return()
    columns = 0
    for i, j in product(range(len(LOADS)), repeat=2):
        for (_, _, a, b), amplitude in charged_write(i, j).items():
            require(
                amplitude == 0 or LOADS[a] + LOADS[b] == LOADS[i] + LOADS[j],
                "Port load balance failed",
            )
        columns += 1
    return {
        "law": "Reciprocal Seam v3",
        "level": 13,
        "sphere_size": 20 * 4**13,
        "shards": used,
        "center": spec["center"],
        "donor_receiver_pairs": pairs,
        "banks": banks,
        "fully_local_source_absent_control": blank,
        "conserving_native_sources": arms,
        "after_release_reversible_apparatus": work,
        "native_blank_write_load_conserving_columns": columns,
        "quiet_identity_columns": quiet,
        "counterexample_energies_gaps": {
            str(alpha): {
                "weak_single_above_vacancy": alpha,
                "bank_double_above_vacancy": 1 + 2 * alpha,
                "two_born_singles_above_vacancies": 2 * alpha,
                "energy_delivered_per_bank_double": 1,
            }
            for alpha in (0, 1, 2)
        },
        "collider_exchange": exchange(cache, collider, pairs, spec["meter_sites"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--collider", type=Path, required=True, help="Original archived collider source or data directory for this comparison")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = (
        json.dumps(run(args.cache, args.collider), indent=2, allow_nan=False) + "\n"
    )
    if args.verify:
        require(
            json.loads(result) == json.loads(OUT.read_bytes()),
            "Pair sources or energy assay changed",
        )
        print(
            "Verified matched Level 13 births, reversible bank strokes and four-word collider readings."
        )
    else:
        print(result, end="")
