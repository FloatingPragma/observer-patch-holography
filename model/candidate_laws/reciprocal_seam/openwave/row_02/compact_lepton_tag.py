"""Prepare and compare charged compact stocks at two independently indexed Level 13 births."""


import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import atan2, cos, log, sin, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import archive_data

import networkx as nx
import numpy as np

from ..row_01.regional_moments import calibrated_turns

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "row_19/level13-collider.json"
RESULT = HERE / "compact-lepton-tag.json"
SHOTS = 131072


def digest(data):
    return sha256(data).hexdigest()


def prepare(modes):
    """The basis records the occupied port address and internal stock value."""
    wave = {(): 1.0}
    for sites, label in modes:
        nxt = {}
        for key, amplitude in wave.items():
            for site, value in sites.items():
                assert all(i != site for i, _ in key)
                nxt[tuple(sorted((*key, (site, label))))] = amplitude * value
        wave = nxt
    assert abs(sum(v * v for v in wave.values()) - 1) < 1e-10
    return wave


def local_terms(wave, graph, occupied_background):
    """Apply the whole-stock exchange and incident sharp contrasts to each input column."""
    per_edge = defaultdict(lambda: [0.0, 0.0])
    output = defaultdict(float)
    for key, value in wave.items():
        stocks = dict(key)
        edges = {tuple(sorted((i, j))) for i in stocks for j in graph[i]}
        for a, b in edges:
            s, t = stocks.get(a), stocks.get(b)
            if s == t:
                continue
            turned = stocks.copy()
            for i, y in ((a, t), (b, s)):
                if y is None:
                    turned.pop(i, None)
                else:
                    turned[i] = y
            swapped = tuple(sorted(turned.items()))
            contrast = int(not occupied_background and ((s is None) != (t is None)))
            output[key] += (0.5 + 8 * contrast) * value
            output[swapped] -= value / 2
            per_edge[a, b][0] += 0.5 * value * (value - wave.get(swapped, 0))
            per_edge[a, b][1] += contrast * value * value
    energy = sum(a * (output.get(k, 0)) for k, a in wave.items())
    variance = sum((v - energy * wave.get(k, 0)) ** 2 for k, v in output.items())
    assert abs(energy - sum(e + 8 * c for e, c in per_edge.values())) < 1e-9
    return energy, variance, per_edge


def energy_panel(wave, graph, background, rng):
    mean, variance, terms = local_terms(wave, graph, background)
    # Separate, independent local binary readings on replicas for each term.
    counts = []
    for (a, b), (e, c) in sorted(terms.items()):
        counts.append(
            [
                a,
                b,
                int(rng.binomial(SHOTS, np.clip(e, 0, 1))),
                int(rng.binomial(SHOTS, np.clip(c, 0, 1))),
            ]
        )
    fitted = sum(x + 8 * y for _, _, x, y in counts) / SHOTS
    return {
        "energy": round(mean, 9),
        "variance": round(variance, 12),
        "measured_energy": round(fitted, 8),
        "edge_shots": SHOTS,
        "edge_counts": counts,
    }


def controlled_phase(energy, rng):
    # Both arms have identical sharp number. Only one arm receives a
    # controlled exposure to the measured chamber Hamiltonian.
    phases = []
    for tau in (1 / 128, 1 / 64):
        angle = -energy * tau
        xc, yc = (
            int(rng.binomial(SHOTS, (1 + v) / 2)) for v in (cos(angle), sin(angle))
        )
        x, y = (2 * n / SHOTS - 1 for n in (xc, yc))
        phases.append(
            {
                "time": tau,
                "issued_per_axis": SHOTS,
                "x_bright": xc,
                "y_bright": yc,
                "absolute_frequency_from_principal_phase": round(-atan2(y, x) / tau, 8),
            }
        )
    return phases


def local_odd_swaps(wave, word):
    output, negative = {}, 0.0
    for key, amplitude in wave.items():
        stocks, sign = dict(key), 1
        for a, b in word:
            x, y = stocks.pop(a, None), stocks.pop(b, None)
            if x is not None and y is not None:
                sign *= -1
            if x is not None:
                stocks[b] = x
            if y is not None:
                stocks[a] = y
        output[tuple(sorted(stocks.items()))] = sign * amplitude
        if sign < 0:
            negative += amplitude**2
    return output, negative


def exterior_transport(wave, permutation):
    output = {}
    for key, amplitude in wave.items():
        mapped = [(permutation[i], label) for i, label in key]
        inversions = sum(
            i > j for n, (i, _) in enumerate(mapped) for j, _ in mapped[n + 1 :]
        )
        output[tuple(sorted(mapped))] = amplitude * (-1) ** inversions
    return output


def stock_permutation(wave, permutation):
    return {
        tuple(sorted((permutation[i], s) for i, s in k)): v for k, v in wave.items()
    }


def overlap(x, y):
    return sum(v * y.get(k, 0) for k, v in x.items())


def fringe(x, y, rng):
    z = overlap(x, y)
    p = np.clip((1 + z) / 2, 0, 1)
    return {
        "real_return": round(z, 9),
        "bright": int(rng.binomial(SHOTS, p)),
        "issued": SHOTS,
    }


def transposition(route):
    edges = list(zip(route, route[1:]))
    return edges + list(reversed(edges[:-1]))


def compile_rotation(graph, rotor, base):
    """Implement the coordinate permutation using only valid internal full-stock swaps."""
    done, word = set(), []
    for first in range(12):
        if first in done:
            continue
        cycle = [first]
        while rotor[cycle[-1]] != first:
            cycle.append(rotor[cycle[-1]])
        done.update(cycle)
        for other in cycle[1:]:
            word.extend(
                (base + a, base + b)
                for a, b in transposition(nx.shortest_path(graph, first, other))
            )
    return word


def enact(n, word, graph):
    origins = list(range(n))
    for a, b in word:
        assert graph.has_edge(a, b)
        origins[a], origins[b] = origins[b], origins[a]
    return np.argsort(origins).tolist()


def measure_charge(rng):
    turns, weights, _ = calibrated_turns()
    result = {}
    for tag, k in (("neutral_upper", 0), ("charged_lower", 1)):
        expected = turns[:, k, k].imag
        counts = rng.binomial(SHOTS, (1 + expected) / 2)
        reading = float(weights @ (2 * counts / SHOTS - 1))
        radius = sqrt(2 * log(800) * float(weights @ weights) / SHOTS)
        assert np.isclose(weights @ expected, -k)
        result[tag] = {
            "by_signed_port": counts.tolist(),
            "issued_per_word": SHOTS,
            "code_charge": round(reading, 9),
            "joint_99_radius": round(radius, 9),
        }
    return result


def run():
    source_raw = SOURCE.read_bytes()
    births = json.loads(source_raw)["measurements"]
    frame_raw = (archive_data() / "compact-exchange-audit.json").read_bytes()
    frames = json.loads(frame_raw)["frames"]
    rng = np.random.default_rng(202612020209)
    local = nx.Graph()
    local.add_nodes_from(range(12))
    local.add_edges_from(births[0]["fixture"]["local_edges"])
    maps = sorted(
        tuple(p[i] for i in range(12))
        for p in nx.algorithms.isomorphism.GraphMatcher(
            local, local
        ).isomorphisms_iter()
    )
    assert len(maps) == 120
    fixture = births[0]["fixture"]
    cells = [m["birth"]["partner_offset"] for m in births] + [
        m["birth"]["source_offset"] for m in births
    ]
    positions = {c: i for i, c in enumerate(cells)}
    graph = nx.Graph()
    graph.add_nodes_from(range(48))
    for i in range(4):
        graph.add_edges_from((12 * i + a, 12 * i + b) for a, b in local.edges())
    for i, a, j, b in fixture["gateways"]:
        left, right = fixture["cells"][i]["offset"], fixture["cells"][j]["offset"]
        if left in positions and right in positions:
            graph.add_edge(12 * positions[left] + a, 12 * positions[right] + b)
    assert graph.number_of_edges() == 123
    measured, mouth_frames, admission = [], [], []
    for i, m in enumerate(births):
        f = m["fixture"]
        for station, port, cell_index in (
            (cells[i], f["partner_internal_port"], f["partner_index"]),
            (cells[i + 2], f["source_internal_port"], 0),
        ):
            mouths = f["cells"][cell_index]["mouths"]
            frame = next(a for a in frames if a["mouths_by_slot"] == mouths)
            projector = (
                np.array(frame["projector_numerators"]) / frame["projector_denominator"]
            )
            p = projector[port, port]
            assert np.isclose(p, 1 / 3)
            amplitudes = projector[:, port] / sqrt(p)
            if station == cells[i]:
                assert np.allclose(amplitudes, f["partner_compact_mode"])
                mouth_frames.append(mouths)
            measured.append(
                (
                    station,
                    {
                        positions[station] * 12 + j: float(v)
                        for j, v in enumerate(amplitudes)
                        if v
                    },
                )
            )
        admission.append(
            {
                "birth": m["birth"],
                "remote_upper_herald_probability": "1/2",
                "central_compact_given_upper": "1/3",
                "both_compact_and_remote_upper": "1/18",
            }
        )
    rays = dict(measured)
    charged = [(rays[c], "D") for c in cells[:2]]
    neutral = [(rays[c], "U") for c in cells[2:]]
    at_both = prepare(charged)
    populations = {
        "empty": [],
        "only_left": charged[:1],
        "only_right": charged[1:],
        "two_charged": charged,
        "two_neutral_witnesses": neutral,
        "four_with_witnesses": charged + neutral,
    }
    chamber = {
        k: energy_panel(prepare(v), graph, False, rng) for k, v in populations.items()
    }
    for k, v in populations.items():
        assert (
            abs(chamber[k]["energy"] - 43 * len(v)) < 1e-9
            and chamber[k]["variance"] < 1e-10
        )
    filled = {
        k: energy_panel(prepare(v), graph, True, rng)
        for k, v in populations.items()
        if all(s == "D" for _, s in v)
    }
    for k, v in filled.items():
        assert v["energy"] == 3 * len(populations[k]) and v["variance"] < 1e-10
    gate = next((a, b) for a, b in graph.edges() if a // 12 == 0 and b // 12 == 1)
    a, b = gate[0], gate[1] % 12
    cross = [
        p
        for p in maps
        if p[a] == b and {p[s] for s in mouth_frames[0]} == set(mouth_frames[1])
    ]
    assert len(cross) == 2
    exchanged = []
    for mapping in cross:
        word = []
        for i in rays[cells[0]]:
            route = nx.shortest_path(local, i, a) + [
                12 + j for j in nx.shortest_path(local, b, mapping[i])
            ]
            word.extend(transposition(route))
        perm = enact(48, word, graph)
        panel = fringe(at_both, stock_permutation(at_both, perm), rng)
        exchanged.append(
            {
                "frame_map": list(mapping),
                "actual_swap_strokes": word,
                "intercell_crossings": sum(x // 12 != y // 12 for x, y in word),
                "pair_interference": panel,
            }
        )
    assert sorted(r["pair_interference"]["real_return"] for r in exchanged) == [0.25, 1]
    # Actual singlet on the same facing gate is a sign-sensitive pointer control.
    singlet = {
        tuple(sorted(((a, "D"), (12 + b, "U")))): 1 / sqrt(2),
        tuple(sorted(((a, "U"), (12 + b, "D")))): -1 / sqrt(2),
    }
    swap_control = fringe(
        singlet, stock_permutation(singlet, enact(48, [gate], graph)), rng
    )
    assert swap_control["real_return"] == -1
    turns = []
    for cell, mouths in enumerate(mouth_frames):
        rotor = next(
            p
            for p in maps
            if all(p[s] == mouths[(j + 1) % 3] for j, s in enumerate(mouths))
        )
        word = compile_rotation(local, rotor, 12 * cell)
        perm = enact(48, word, graph)
        assert all(perm[12 * cell + j] == 12 * cell + rotor[j] for j in range(12))
        x = prepare(charged[cell : cell + 1])
        rotation = [
            fringe(x, stock_permutation(x, enact(48, word * k, graph)), rng)
            for k in (1, 2, 3)
        ]
        assert [r["real_return"] for r in rotation] == [-0.5, -0.5, 1]
        turns.append(
            {
                "station": cells[cell],
                "coordinate_rotor": list(rotor),
                "one_step_strokes": word,
                "relative_fringe_after_120_240_360_degrees": rotation,
            }
        )
    # Full SU(2) turn supplied as a separate internal operation leaves vacuum
    # fixed and multiplies each weak SINGLE by -1, independent of its weak sign.
    weak_axis = np.array([[1, 1j], [-1j, -1]]) / sqrt(2)
    weak_third = np.eye(2) * cos(np.pi / 3) - 1j * sin(np.pi / 3) * weak_axis
    internal_full = np.linalg.matrix_power(weak_third, 3)
    assert np.allclose(internal_full, -np.eye(2))
    parity = {
        name: {
            "simultaneous_internal_turn_on_occupied_chamber": round(
                float(internal_full[1, 1].real ** len(v)), 9
            ),
            "turn_both_matched_filled_cells": 1,
        }
        for name, v in populations.items()
    }
    for result, mapping in zip(exchanged, cross, strict=True):
        word = result["actual_swap_strokes"]
        local_wave, negative = local_odd_swaps(at_both, word)
        perm = enact(48, word, graph)
        result["experimental_alternative_local_phase_on_two_occupied_endpoints"] = {
            "minus_path_probability": round(negative, 9),
            "pair_fringe": fringe(at_both, local_wave, rng),
        }
        result["experimental_alternative_exterior_square_transport"] = fringe(
            at_both, exterior_transport(at_both, perm), rng
        )
    for collection in (chamber, filled):
        for target in collection.values():
            target["controlled_clock_on_matched_tag_and_exposure"] = controlled_phase(
                target["energy"], rng
            )
    rep_count = 1048576
    counts = rng.multinomial(
        rep_count, [1 / 18**2, 2 * (1 / 18) * (17 / 18), (17 / 18) ** 2]
    )
    return {
        "source_sha256": digest(source_raw),
        "projectors_sha256": digest(frame_raw),
        "actual_chamber_cells": cells,
        "observed_birth_arms": admission,
        "two_birth_admission": {
            "issued": rep_count,
            "both_one_neither_paired_heralds": counts.tolist(),
        },
        "empty_background_energy_by_target": chamber,
        "equal_upper_background_energy_by_target": filled,
        "signed_charge_readout_on_each_chamber_target": [
            measure_charge(rng),
            measure_charge(rng),
        ],
        "full_stock_exchanges_between_distinct_central_cells": exchanged,
        "negative_singlet_pointer_control": swap_control,
        "chart_rotation_on_same_tag": turns,
        "additional_internal_lift_control": parity,
        "limits": "Reproduced birth spin measurements, inward swaps, local compact projection, weighted chamber, charge interferometer and controlled route are additional instruments on native ports. A rest-like exchange energy and exchange of native stocks have no independently established relativistic spacetime action.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if json.loads(json.dumps(result, allow_nan=False)) != json.loads(
            RESULT.read_bytes()
        ):
            raise ValueError(
                "Compact charged-source experiment differs from its receipt"
            )
        print(
            "Verified charged compact gap, joint energy, full-turn and stock-exchange interferometers on both native births."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
