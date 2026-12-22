"""Test the OW-26 return-time ruler on the first archived level-202 center cut."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier

from .center_front import first_internal, run as check_front
from .dynamic_slice import READER, rotation, wide_draws
from .lss202_geometry.topology import Topology
from .lss202_records import RecordArchive


RECEIPT = Path(__file__).with_name("center_release_geometry.json")
EDGES = tuple(sorted(mv.LABELLING))
TRIANGLES = tuple(sorted(carrier.cell().faces()))
SEEDS = (2026113017, 2026113019)
TRIALS = 2**20
CLOCK_RATE = 0.5
TAIL = 0.01 / (2 * len(SEEDS) * len(EDGES))
RULER = (
    "model/candidate_laws/mamenas_visser/openwave/gravity_geometry/"
    "row26_stationarity/refined_geometry/README.md#reconstructing-an-enclosed-volume"
)


def read_cut(records, topology):
    front = check_front(records, topology)
    layout = Topology.load(topology)
    owner = int(front["owner"])
    home = layout.owners.index(owner)
    with records.open("rb") as stream:
        archive = RecordArchive(stream)
        row = archive.owner_row(owner)
        word = int(archive.map_array("words")[row])
        banks = archive.map_array("sign_banks")[0, row].tolist()
        clicks = archive.map_array("click_words")[0, row].tolist()
    stocks, sectors = first_internal(banks, word)
    unchanged = set(range(12))
    for seam, bank in zip(mv.LABELLING, banks[:30], strict=True):
        if bank:
            unchanged.difference_update(seam)
    frames = mv.port_vectors()
    for slot, gateway in enumerate(front["gateways"]):
        port, peer_port = gateway["center_port"], gateway["peer_port"]
        peer = int(layout.neighbors[home, slot])
        pair = (port, peer_port) if owner < layout.owners[peer] else (peer_port, port)
        marks = banks[30 + slot].bit_count()
        if marks and not all(np.array_equal(frame[port], -frame[peer_port]) for frame in frames):
            unchanged.discard(port)
        stocks[port] = rotation(*pair, marks) @ stocks[port]
    probabilities = np.clip(1 - abs(stocks[np.arange(12), 3 * sectors])**2, 0, 1)
    uniforms = wide_draws(202)(0, READER, 0, (owner,), 24).reshape(2, 12)
    np.testing.assert_array_equal((uniforms < probabilities) @ (1 << np.arange(12)), clicks)
    return front, stocks, sectors, word, banks, clicks, unchanged


def negative_probability(left, right):
    return float(np.clip((1 - abs(np.vdot(left, right))**2) / 2, 0, 0.5))


def edge_rates(stocks, sectors, unchanged):
    rates = {}
    for p, q in EDGES:
        left, right = stocks[p], stocks[q]
        probability = negative_probability(left, right)
        untouched_parallel = p in unchanged and q in unchanged and sectors[p] == sectors[q]
        if untouched_parallel:
            np.testing.assert_array_equal(left, right)
            np.testing.assert_allclose(probability, 0, atol=2e-15)
            probability = 0.0
        if probability == 0 and not untouched_parallel:
            raise ValueError(f"The zero probability on edge {(p, q)} needs an exact witness")
        # Each isolated native comparison turns both endpoint stocks together.
        for count in (0, 1, 2, 3, 4):
            turn = rotation(p, q, count)
            np.testing.assert_allclose(
                negative_probability(turn @ left, turn @ right), probability, atol=2e-15
            )
        rates[p, q] = probability
    return rates


def record_returns(rng, probability):
    if probability == 0:
        return {
            "negative_marks": int(rng.binomial(TRIALS, probability)),
            "negative_rate_upper": float(-np.expm1(np.log(TAIL) / TRIALS)),
            "half_round_trip": None,
            "interval": None,
        }
    # In the registered instrument the mark stream competes with an independent
    # half-rate clock. A round trip closes on its second negative mark.
    successes = 2 * TRIALS
    ticks = int(rng.negative_binomial(successes, probability / (CLOCK_RATE + probability)))
    low = beta.ppf(TAIL, successes, ticks + 1)
    high = beta.ppf(1 - TAIL, successes, ticks)
    return {
        "total_clock_ticks": ticks,
        "half_round_trip": ticks / successes,
        "interval": [float((1 - high) / high), float((1 - low) / low)],
    }


def compare_triangles(rates, readings):
    result = []
    for a, b, c in TRIANGLES:
        edges = ((a, b), (a, c), (b, c))
        missing = [edge for edge in edges if rates[edge] == 0]
        report = {"triangle": [a, b, c], "nonreturning_edges": missing}
        if not missing:
            direct = min(edges, key=rates.__getitem__)
            via = [edge for edge in edges if edge != direct]
            predicted_excess = 0.5 / rates[direct] - sum(0.5 / rates[edge] for edge in via)
            lower_bounds = [
                bank[direct]["interval"][0] - sum(bank[e]["interval"][1] for e in via)
                for bank in readings
            ]
            report.update(
                tested_edge=direct,
                direct_minus_two_legs=predicted_excess,
                simultaneous_lower_bounds=lower_bounds,
            )
        result.append(report)
    return result


def run(records, topology):
    front, stocks, sectors, sector_word, banks, click_words, unchanged = read_cut(records, topology)
    rates = edge_rates(stocks, sectors, unchanged)
    readers = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        readers.append({edge: record_returns(rng, rates[edge]) for edge in EDGES})
    triangles = compare_triangles(rates, readers)
    directions, _ = mv.port_vectors()
    axes = directions / np.linalg.norm(directions, axis=1)[:, None]
    ordinary_rates = [negative_probability(axes[p], axes[q]) for p, q in EDGES]
    np.testing.assert_allclose(ordinary_rates, 0.4, atol=1e-15, rtol=0)
    return {
        "archive": {
            "owner": front["owner"],
            "array_hashes": front["source_array_hashes"],
            "topology_digest": front["topology_digest"],
            "sweep": front["sweep"],
            "center_reference_visits": front["center_clock_reference_visits"],
            "sector_word": sector_word,
            "comparison_banks": banks,
            "two_station_click_words": click_words,
            "ports_with_no_turn_on_cut": sorted(unchanged),
        },
        "matched_copy_instrument": {
            "ruler_source": RULER,
            "ordinary_axis_reference_expected_half_round_trip": 1.25,
            "copy_scope": "Independent isolated-link acquisitions on replayed first-cut stocks",
            "clock_unit": "Auxiliary half-rate clock ticks",
            "clock_rate_per_unit_mark_opportunity": CLOCK_RATE,
            "seeds": SEEDS,
            "round_trips_per_finite_edge_and_bank": TRIALS,
            "comparison_opportunities_per_zero_rate_edge_and_bank": TRIALS,
            "simultaneous_confidence": 0.99,
        },
        "edge_readings": [
            {
                "edge": edge,
                "negative_rate": rates[edge],
                "expected_half_round_trip": CLOCK_RATE / rates[edge] if rates[edge] else None,
                "simulated_clock_readings": [bank[edge] for bank in readers],
            }
            for edge in EDGES
        ],
        "triangle_readings": triangles,
        "nonreturning_native_edges": sum(rate == 0 for rate in rates.values()),
        "triangles_with_all_three_finite_returns": sum(not t["nonreturning_edges"] for t in triangles),
        "certified_triangle_violations_in_both_banks": sum(
            bool(bounds) and min(bounds) > 0
            for bounds in (t.get("simultaneous_lower_bounds", []) for t in triangles)
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(
        json.dumps(run(args.records, args.topology), allow_nan=False),
        parse_float=lambda text: float(f"{float(text):.11g}"),
    )
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif encoded != RECEIPT.read_text():
        raise SystemExit("Center release geometry differs from the receipt")
    print(f"Verified {len(result['edge_readings'])} edges and {len(result['triangle_readings'])} triangles.")


if __name__ == "__main__":
    main()
