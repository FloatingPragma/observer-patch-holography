"""Test the signed SWAP boundary current together with local energy pointers."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..delayed_field_apertures import __main__ as delayed
from ..formed_source_work import __main__ as formed
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..retained_boundary_delay import __main__ as retained
from ..source_removed_field import __main__ as field

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (285131, 285139)
SHOTS = 2**18
TOL = 2e-12
STOPS = (0, 1, 3, 4, 7)
PAUSES = (0, 3)
SWAP = np.array([[0, 1], [1, 0]])
RIGHT_OCCUPATION = np.diag([0, 1])
IDENTITY = np.eye(2)
CURRENT = 1j * (RIGHT_OCCUPATION @ SWAP - SWAP @ RIGHT_OCCUPATION)
STRENGTH = 3 / 5
COHERENCE = 16 / 25
SIGNS = np.array([-1, 1])


def round_entries(x):
    return np.round(x, 12).tolist()


def instrument(density):
    """Both local occupation pointers followed by one two-end current pointer."""
    tensor = np.zeros((2, 2, 2))
    for i, source in enumerate(SIGNS):
        for j, pickup in enumerate(SIGNS):
            weights = np.sqrt((1 + source * STRENGTH * np.array([1, -1])) / 2)
            weights *= np.sqrt((1 + pickup * STRENGTH * np.array([-1, 1])) / 2)
            branch = weights[:, None] * density * weights[None, :]
            for k, flow in enumerate(SIGNS):
                effect = (IDENTITY + flow * CURRENT) / 2
                tensor[i, j, k] = (effect @ branch).trace().real
    np.testing.assert_allclose(tensor.sum(), density.trace().real, atol=TOL, rtol=0)
    return np.maximum(tensor, 0)


def values(probability):
    total = probability.sum()
    return np.array(
        [
            np.sum(probability * SIGNS[:, None, None]) / (2 * STRENGTH) + total / 2,
            np.sum(probability * SIGNS[None, :, None]) / (2 * STRENGTH) + total / 2,
            np.sum(probability * SIGNS) / COHERENCE,
        ]
    )


def native_outputs(source):
    reference = np.eye(2)[:, source]
    incoming = np.outer(reference, reference)
    retained = []
    for sign in SIGNS:
        p = (IDENTITY + sign * SWAP) / 2
        np.testing.assert_array_equal(p @ CURRENT @ p, 0)
        retained.append(p @ incoming @ p)
    control = {}
    for sign in SIGNS:
        u = (IDENTITY + sign * 1j * SWAP) / np.sqrt(2)
        control[str(sign)] = u @ incoming @ u.conj().T
    np.testing.assert_array_equal(control["1"].diagonal(), control["-1"].diagonal())
    return incoming, sum(retained), control


def calibrate_pointer():
    np.testing.assert_array_equal(SWAP @ CURRENT @ SWAP, -CURRENT)
    data = {}
    for source in (0, 1):
        ordinary_book, native, both = native_outputs(source)
        laws = {
            "ordinary": ordinary_book,
            "retained": native,
            "coherent_negative": both["-1"],
            "coherent_positive": both["1"],
            "coherent_then_sharp_location": np.diag(both["1"].diagonal()),
        }
        data[str(source)] = {}
        for j, (name, density) in enumerate(laws.items()):
            p = instrument(density)
            direct = values(p)
            exact = [
                density[0, 0].real,
                density[1, 1].real,
                (CURRENT @ density).trace().real,
            ]
            np.testing.assert_allclose(direct, exact, atol=TOL, rtol=0)
            banks = {
                str(s): counts(
                    np.random.default_rng([s, 285145, source, j, i]), p, SHOTS
                ).tolist()
                for i, s in enumerate(STATIONS)
            }
            data[str(source)][name] = {
                "signed_source_pickup_and_joint_current": round_entries(direct),
                "joint_pointer_law": round_entries(p),
                "independent_calibration_banks": banks,
            }
    return data


def retained_sharp_all_counts(bases, turns):
    """Independently check the two turn reserves for the sharp work controls."""
    law = field.turn_meters(bases, turns)
    support = {}
    for count, endpoints in enumerate(law):
        support[str(count)] = []
        for local_meter in endpoints:
            totals = []
            for r, table in enumerate(local_meter):
                end, reserve = np.indices((3, ordinary.LEVELS))
                np.testing.assert_array_equal(
                    table.sum(axis=0) * (end + reserve != r + ordinary.COLD_STORE), 0
                )
                totals.append(int(np.count_nonzero(table)))
            support[str(count)].append(totals)
    return support


def local_port_embedding(basis, turns):
    pair = np.stack(
        (np.kron(basis[:, 1], basis[:, 0]), np.kron(basis[:, 0], basis[:, 1])), axis=1
    )
    transported = [np.kron(turn, turn) @ pair for turn in turns]
    _, _, calibrations = native_outputs(0)
    for matrix in transported:
        np.testing.assert_allclose(matrix.conj().T @ matrix, IDENTITY, atol=TOL, rtol=0)
        negative, positive = [
            (matrix @ rho @ matrix.conj().T).reshape(3, 3, 3, 3)
            for rho in calibrations.values()
        ]
        for slot in (0, 1):
            np.testing.assert_allclose(
                np.trace(negative, axis1=slot, axis2=slot + 2),
                np.trace(positive, axis1=slot, axis2=slot + 2),
                atol=TOL,
                rtol=0,
            )
    return transported


def mixture_references(topology, ring, graph, far):
    axes, catalogue, _ = retained.marked_catalogue(topology, ring)
    offered = {}
    for owner, e in catalogue.items():
        choices = {}
        for size in (1, 2, 3):
            for allocation in combinations(sorted(e), size):
                mean = tuple(
                    sp.expand(sum(axes[seam][coordinate] for seam in allocation) / size)
                    for coordinate in range(3)
                )
                if any(mean):
                    choices.setdefault(mean, []).append(allocation)
        offered[owner] = choices
    cases = []
    for mean in sorted(
        offered[ordinary.SOURCE[0]].keys() & offered[far[0]].keys(), key=str
    ):
        eligible = {
            owner
            for owner, offered_on_owner in offered.items()
            if mean in offered_on_owner
        }
        permitted = {
            point: [peer for peer in neighbors if peer[0] in eligible]
            for point, neighbors in graph.items()
            if point[0] in eligible
        }
        tree = ordinary.survey.shortest_routes(permitted, ordinary.SOURCE)
        cases.append(
            {
                "signed_mean_native_axis": list(map(str, mean)),
                "independent_choices": {
                    str(o): offered[o][mean] for o in sorted(eligible)
                },
                "far_reached": far in tree,
            }
        )
    return {
        "nonzero_distinct_operator_counts_by_owner": {
            str(o): len(x) for o, x in sorted(offered.items())
        },
        "source_and_opposite_shared_operators": cases,
        "compatible_routes": sum(x["far_reached"] for x in cases),
    }


def range_readings(graph, far):
    tree = ordinary.survey.shortest_routes(graph, ordinary.SOURCE)
    result = {}
    for leg, target in {"near": ordinary.PICKUP, "far": far}.items():
        p = ordinary.survey.path_to(ordinary.SOURCE, target, tree)
        result[leg] = [
            {
                "key": ordinary.relay.echo(
                    route, np.random.default_rng([285149, target[0], i])
                ),
                "marker": ordinary.relay.marker(
                    route, np.random.default_rng([285151, target[0], i])
                ),
            }
            for i, route in enumerate((p, p[::-1]))
        ]
    return result


def samples(law, population, rng):
    # A complete bank keeps both refused input rungs. Passing each sign to the
    # receiver would change the apparatus, so the detector sees only this law.
    population = np.asarray(population)
    acceptance = float(population[1])
    predicted = np.r_[law.ravel() * acceptance, population[[0, 2]]]
    raw = counts(rng, predicted, SHOTS)
    np.testing.assert_array_less(abs(raw / SHOTS - predicted), radius(SHOTS))
    return raw.tolist()


def aperture_banks(source, population, word, date, seed, embeddings):
    data = {}
    incoming, retained_law, supplied = native_outputs(source)
    for pause in PAUSES:
        readings = {}
        for t in STOPS:
            n = 0 if t == 0 else word[t - 1].bit_count()
            reference = embeddings[n]
            modes = {
                "ordinary": incoming,
                "retained": retained_law,
                "coherent_negative": supplied["-1"],
                "coherent_positive": supplied["1"],
                "source_removed": np.zeros_like(incoming),
            }
            comparisons = {}
            for k, (mode, after) in enumerate(modes.items()):
                seen = after if t > pause or mode == "source_removed" else incoming
                native_delivery = reference @ seen @ reference.conj().T
                probability = instrument(
                    reference.conj().T @ native_delivery @ reference
                )
                signal = values(probability)
                if mode in ("ordinary", "retained", "source_removed") or t <= pause:
                    np.testing.assert_allclose(signal[2], 0, atol=TOL, rtol=0)
                if mode == "ordinary":
                    np.testing.assert_array_equal(
                        signal[:2].round(12), np.eye(2)[source]
                    )
                if mode == "retained" and t > pause:
                    np.testing.assert_allclose(signal[:2], [0.5, 0.5], atol=TOL, rtol=0)
                banks = {}
                for s in STATIONS:
                    rng = np.random.default_rng([s, date, seed, source, pause, t, k])
                    banks[str(s)] = samples(
                        probability,
                        [1, 0, 0] if mode == "source_removed" else population,
                        rng,
                    )
                comparisons[mode] = {
                    "left_energy_right_energy_current_given_one_rung": round_entries(
                        signal
                    ),
                    "samples": banks,
                }
            readings[str(t)] = {"posted_count": n, "comparison": comparisons}
        data[str(pause)] = readings
    return data


def acquire():
    t, archive, idx, dirs, _, _ = ordinary.closed.enroll()
    _, _, _, _, info = ordinary.circuit_carrier(t, idx, dirs)
    ring = info["cycle"]
    far = ordinary.range_protocol.opposite_pickup(ring)
    graph = ordinary.survey.graph(
        [p["owner"] for p in ring], [tuple(map(tuple, p["gateway"])) for p in ring]
    )
    ruler = range_readings(graph, far)
    clock_route = mixture_references(t, ring, graph, far)
    a, b = ordinary.SOURCE, ordinary.PICKUP
    by_row = {o["row"]: i for i, o in enumerate(t["enrolled_owners"])}
    refs = [retained.local_clock(row, (1, 8), 285143) for row, _ in (a, b)]
    bases = [x[0] for x in refs]
    np.testing.assert_array_equal(*bases)
    gate, _ = heat.contact(t, by_row, a, b)
    turns = [formed.rotation(gate, n, 1) for n in range(9)]
    supports = retained_sharp_all_counts(bases, turns)
    embeddings = local_port_embedding(bases[0], turns)
    earlier = json.loads(delayed.OUT.read_text())
    words = {row["date"]: row["books"] for row in earlier["held_dates"]}
    report = []

    def booking(**book):
        if book["lag"]:
            return
        date = book["start"]
        population = []
        for (row, port), basis in zip((a, b), bases, strict=True):
            wave = ordinary.get_stock(t, book, by_row[row], port, 1)
            population.append(abs(basis.conj().T @ wave) ** 2)
        for value in population:
            np.testing.assert_allclose(value.sum(), 1, atol=TOL, rtol=0)
        panels = []
        for seed, chosen in words[date].items():
            word = chosen["complete_gateway_word"]
            assert len(word) == 64
            # Use the actual formed population from the appropriate emitter.
            forward = aperture_banks(
                0, population[0], word, date, int(seed), embeddings
            )
            reverse = aperture_banks(
                1, population[1], word, date, int(seed), embeddings
            )
            panels.append(
                {
                    "seed": seed,
                    "ordinary_complete_word": word,
                    "forward": forward,
                    "reverse": reverse,
                }
            )
        report.append(
            {
                "date": date,
                "actual_formed_rung_probabilities": round_entries(np.array(population)),
                "books": panels,
            }
        )

    replay = ordinary.routes.run(
        tuple(d - 1 for d in sorted(words)),
        topology=t,
        source=archive,
        record_booking=booking,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "ordinary_parent_sha256": digest(delayed.OUT),
        "retained_parent_sha256": digest(retained.OUT),
        "native_archive_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "endpoint_reference_clocks": [x[1] for x in refs],
        "independent_rulers": ruler,
        "composite_reference_catalogue": clock_route,
        "local_reserve_sharp_support": supports,
        "two_end_pointer_calibration_laws": calibrate_pointer(),
        "pointer_strength": STRENGTH,
        "joint_current_gain": COHERENCE,
        "shots_per_bank": SHOTS,
        "held_dates": report,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    if p.parse_args().write:
        OUT.write_text(data)
    elif data != OUT.read_text():
        raise SystemExit("The joint current aperture differs from replay")
    print(
        "Verified the retained current aperture and composite native reference catalogue"
    )
