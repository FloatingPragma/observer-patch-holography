"""Compare metered field work with source-removed native word replay."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from ...observer_atlas.smart_batch.records import counts, digest
from ...row_11.large_slice.boson_search.gateway_pair_field import (
    __main__ as gateway_field,
)
from ...row_11.large_slice.boson_search.paired_field_coherent_arrival import (
    __main__ as paired,
)
from ...row_11.large_slice.boson_search.sourced_field_capture.__main__ import field_read
from ..coherent_gateway_history import __main__ as coherence
from ..formed_source_work import __main__ as formed
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (245143, 245149)
SHOTS = 2**30
STEP = gateway_field.LOAD_STEP
TOL = 2e-12
RUNG = range(3)
ARMS = ("ordinary", "local_faces", "pair_split", "paired_field", "retained_material")


def field_calibration(topology, cycle, orientations):
    boundary, local, _, modes, geometry = ordinary.circuit_carrier(
        topology, cycle, orientations
    )
    source, pickup = modes
    pairs, _ = gateway_field.paired_modes(topology, cycle, geometry["cycle"], local)
    (direct,) = (
        i
        for i, row in enumerate(geometry["cycle"])
        if set(map(tuple, row["gateway"])) == {ordinary.SOURCE, ordinary.PICKUP}
    )
    np.testing.assert_array_equal((local @ pickup) @ (local @ source), 0)
    modes_normalized = [mode / np.sqrt(3) for mode in modes]
    _, local_book = field_read(boundary, local, *modes_normalized, 1, STEP)
    _, _, split = paired.pulse(boundary, local, pairs, modes, set(), 1)
    _, _, joined = paired.pulse(boundary, local, pairs, modes, {direct}, 1)
    eta = 2 * Fraction(joined["exact_pickup_energy"])
    assert 0 < eta < 1
    assert local_book["receiver_store_credit"] == 0
    assert Fraction(split["exact_pickup_energy"]) == 0
    return (
        geometry["cycle"],
        eta,
        {
            "field_step_in_model_units": gateway_field.STEP,
            "load_appointment": STEP,
            "local_faces_source_pickup_residual": [
                local_book[key]
                for key in (
                    "source_store_debit",
                    "receiver_store_credit",
                    "staggered_field_energy_at_end",
                )
            ],
            "split_pair_source_pickup_residual": [
                split[key]
                for key in (
                    "source_model_energy",
                    "pickup_model_energy",
                    "residual_model_energy",
                )
            ],
            "paired_source_pickup_residual": [
                joined[key]
                for key in (
                    "source_model_energy",
                    "pickup_model_energy",
                    "residual_model_energy",
                )
            ],
            "supplied_one_rung_model_energy": 0.5,
            "exact_paired_pickup_fraction": str(eta),
            "exact_retained_material_probability": "1/2",
        },
    )


def range_receipt(cycle, endpoints):
    graph = ordinary.survey.graph(
        [x["owner"] for x in cycle], [tuple(map(tuple, x["gateway"])) for x in cycle]
    )
    tree = ordinary.survey.shortest_routes(graph, ordinary.SOURCE)
    ranges = {}
    for name, target in endpoints.items():
        path = ordinary.survey.path_to(ordinary.SOURCE, target, tree)
        banks = []
        for sign, route in enumerate((path, path[::-1])):
            banks.append(
                {
                    "key": ordinary.relay.echo(
                        route, np.random.default_rng([245161, target[0], sign])
                    ),
                    "marker": ordinary.relay.marker(
                        route, np.random.default_rng([245169, target[0], sign])
                    ),
                }
            )
        ranges[name] = {"path": path, "outward_reciprocal": banks}
    return ranges


def replay_receiver(initial, tags, bases, ports, chart, turns, date, seed, held):
    rng = np.random.default_rng([seed, date, ports[0]])
    internal = rng.random((coherence.HISTORY, 2, 30, 8))
    rng.random((coherence.HISTORY, 8))
    terminal_draws = rng.random((coherence.HISTORY, 2, 12))
    word = held["live_gateway_word"]
    assert len(word) == coherence.HISTORY
    receiver = initial[1].copy()
    receiver[ports[1]] = bases[1][:, 0]
    replay = coherence.receiver_controls(
        receiver, tags[1], ports[1], chart, turns, date, internal[:, 1], word
    )
    observed = coherence.terminal_words(replay, terminal_draws)
    np.testing.assert_array_equal(
        observed, held["live_and_transplanted_receiver_words"]
    )
    for stop in coherence.READINGS:
        probability = coherence.coherent_readouts(replay[stop - 1, ports[1]], bases[1])
        assert [coherence.rounded(p) for p in probability] == held["records"][
            str(stop)
        ]["pickup_read_law_and_two_phase_probabilities"]
    return word


def branch_law(p, arm, eta, source_available):
    # The four coordinates are entry donor, surviving donor, cold pickup,
    # and undelivered field. Keep all refusal ranks in the denominator.
    branches = np.zeros((3, 3, 3, 3))
    for entry, weight in enumerate(p if source_available else (1, 0, 0)):
        if arm == "retained_material" and entry:
            branches[entry, entry, 0, 0] = weight / 2
            branches[entry, 0, entry, 0] = weight / 2
        elif arm in ("local_faces", "pair_split", "paired_field") and entry == 1:
            arrive = float(eta) if arm == "paired_field" else 0
            branches[entry, 0, 1, 0] = weight * arrive
            branches[entry, 0, 0, 1] = weight * (1 - arrive)
        else:
            branches[entry, entry, 0, 0] = weight
    return branches


def turn_meters(bases, turns):
    return [
        [
            [
                heat.local_tables(
                    np.eye(3)[r], b.conj().T @ turn @ b, ordinary.COLD_STORE
                )
                for r in RUNG
            ]
            for b in bases
        ]
        for turn in turns
    ]


def meter(rng, p, local_meters):
    draws = counts(rng, p, SHOTS)
    memories = np.zeros((2, 3, ordinary.LEVELS), dtype=np.int64)
    work = np.zeros((3, 3, 3), dtype=np.int64)
    debit = ordinary.COLD_STORE - np.arange(ordinary.LEVELS)
    for entry, donor, pickup, field in np.argwhere(draws):
        quantity = int(draws[entry, donor, pickup, field])
        recovered = []
        for end, rung in enumerate((donor, pickup)):
            raw = counts(rng, local_meters[end][rung], quantity)
            corrected = heat.corrected_histogram(raw, ordinary.COLD_STORE)
            assert corrected[rung] == quantity
            final_material_and_reserve = raw.sum(axis=0)
            memories[end] += final_material_and_reserve
            recovered.append(
                np.unique(
                    np.argwhere(final_material_and_reserve) @ np.array([1, 1])
                    - ordinary.COLD_STORE
                ).item()
            )
            assert not np.any(
                final_material_and_reserve * ((np.arange(3)[:, None] - debit) != rung)
            )
        lost = entry - recovered[0]
        received = recovered[1]
        assert lost >= 0 and lost == received + field
        work[lost, received, field] += quantity
    assert work.sum() == SHOTS
    return {
        "joint_corrected_loss_gain_residual_counts": work.tolist(),
        "private_final_source_and_pickup_material_reserves": memories.tolist(),
        "initial_donor_rung_counts": draws.sum(axis=(1, 2, 3)).tolist(),
        "matched_positive_loss_gain": int(sum(work[r, r, 0] for r in (1, 2))),
    }


def assay(population, eta, meters, date, history_seed):
    result = {}
    for a, arm in enumerate(ARMS):
        result[arm] = {}
        for source in (True, False):
            branch = branch_law(population, arm, eta, source)
            panels = {}
            for station in STATIONS:
                rng = np.random.default_rng([station, date, history_seed, a, source])
                panels[str(station)] = meter(rng, branch, meters)
            if not source or arm in ("ordinary", "local_faces", "pair_split"):
                assert all(not x["matched_positive_loss_gain"] for x in panels.values())
            result[arm]["source_kept" if source else "source_removed_same_word"] = (
                panels
            )
    return result


def qualified_calibration(held, eta):
    """Condition on the recorded source-rung exposures at each station."""
    result = {}
    for station in map(str, STATIONS):
        books = [
            pair["arms"]["paired_field"]["source_kept"][station]
            for date in held
            for pair in date["word_pairs"].values()
        ]
        qualified = sum(b["initial_donor_rung_counts"][1] for b in books)
        paid = sum(b["matched_positive_loss_gain"] for b in books)
        interval = (
            beta.ppf(0.0025, paid, qualified - paid + 1),
            beta.ppf(0.9975, paid + 1, qualified - paid),
        )
        assert interval[0] < float(eta) < interval[1]
        result[station] = {
            "source_rung_one_exposure": qualified,
            "matched_positive_loss_gain": paid,
            "capture_per_eligible_rung_simultaneous_99pct": [
                round(float(x), 12) for x in interval
            ],
        }
    return result


def acquire():
    topology, archive, cycle, orientation, _, _ = ordinary.closed.enroll()
    ring, eta, calibration = field_calibration(topology, cycle, orientation)
    near = (ordinary.SOURCE, ordinary.PICKUP)
    far = ordinary.range_protocol.opposite_pickup(ring)
    ranges = range_receipt(ring, {"near": near[1], "far": far})
    owners = topology["enrolled_owners"]
    by_row = {o["row"]: i for i, o in enumerate(owners)}
    indices = [by_row[row] for row, _ in near]
    ports = tuple(port for _, port in near)
    tags = np.array(
        [[(owners[i]["sector_word"] >> p) & 1 for p in range(12)] for i in indices]
    )
    assert [t[p] for t, p in zip(tags, ports, strict=True)] == [1, 1]
    refs = [ordinary.chart(owners[i], 1) for i in indices]
    bases = [basis for basis, _ in refs]
    chart = np.array(
        [
            [[formed.rotation(e, n, sector) for sector in range(2)] for n in range(9)]
            for e in ordinary.law.LABELLING
        ]
    )
    gateway, _ = heat.contact(topology, by_row, *near)
    turns = [formed.rotation(gateway, n, 1) for n in range(9)]
    local_turn_meters = turn_meters(bases, turns)
    history = json.loads(coherence.OUT.read_text())
    histories = {
        d["date"]: d["directions"]["forward"]["formed"]["coherent_readouts"]
        for d in history["held_dates"]
    }
    result = []

    def booking(**datum):
        if datum["lag"]:
            return
        date = datum["start"]
        stock = coherence.stock_at_cut(topology, datum, indices, tags)
        population = abs(bases[0].conj().T @ stock[0, ports[0]]) ** 2
        np.testing.assert_allclose(population @ np.arange(3), 1, atol=TOL, rtol=0)
        panel = {}
        for seed, held in histories[date].items():
            word = replay_receiver(
                stock, tags, bases, ports, chart, turns, date, int(seed), held
            )
            posted = word[STEP - 1].bit_count()
            panel[seed] = {
                "complete_word": word,
                "posted_count_at_field_pickup": posted,
                "arms": assay(
                    population, eta, local_turn_meters[posted], date, int(seed)
                ),
            }
        result.append(
            {
                "date": date,
                "source_rung_law": np.round(population, 12).tolist(),
                "word_pairs": panel,
            }
        )

    replay = ordinary.routes.run(
        tuple(d - 1 for d in sorted(histories)),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    assert len(result) == len(histories) == 16
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "coherent_gateway_history_sha256": digest(coherence.OUT),
        "paired_showy_calibration_sha256": digest(paired.OUT),
        "archive_comparison_and_terminal_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "source_removed_replayed_terminal_bits": 16 * 2 * coherence.HISTORY * 2 * 12,
        "reference_gaps": [card for _, card in refs],
        "field": calibration,
        "qualified_capture_comparison": qualified_calibration(result, eta),
        "independent_ranges": ranges,
        "shots_per_book_and_station": SHOTS,
        "held_dates": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = acquire()
    rendered = json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        OUT.write_text(rendered)
    elif OUT.read_text() != rendered:
        raise SystemExit("The source-removed field receipt differs from replay")
    print("Verified complete-word controls, private work meters and ranged field panel")
