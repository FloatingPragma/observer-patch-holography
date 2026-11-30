"""Enroll recorded gateway-to-internal paths for the charged clock comparison."""

import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..lepton_search import measure as held


HERE = Path(__file__).resolve().parent
SETTINGS = range(1, 5)
ZERO_CLOCK = (0, 0)
OUTCOMES = (
    "not_singleton",
    "no_marked_gateway",
    "reciprocal_outside_core",
    "reciprocal_port_marked",
    "no_clear_internal_exit",
    "eligible",
)


@cache
def clock_squared(ports, count):
    """Return the (1, φ) coefficients of (40g/π)² for the charged line."""
    kind = held.orientation(*ports)
    if kind == "antipodal":
        coefficients, point_gap = ZERO_CLOCK, 0.0
    else:
        clock = held.CLASSES.index(kind), count
        coefficients = held.polynomial(clock, 1)
        point_gap = held.gap(clock, 1)
    # Independently check the menu against the actual charged native turn.
    eigenvalues = np.linalg.eigvals(held.sim.rotation(*ports, count)[3:, 3:])
    np.testing.assert_allclose(
        np.sort(np.angle(eigenvalues)), [-point_gap, 0.0, point_gap], rtol=0, atol=2e-13
    )
    return coefficients, point_gap


def same_cell_control(source):
    path = HERE / "matched.json.gz"
    with gzip.open(path, "rt") as stream:
        receipt = json.load(stream)
    for key in ("records_sha256", "topology_sha256"):
        assert receipt["source"][key] == source[key]
    settings = [(tuple(booking[:2]), booking[2]) for booking in receipt["bookings"]]
    left, right = [clock_squared(ports, count)[0] for ports, count in settings]
    assert left == right != ZERO_CLOCK
    for lab in receipt["labs"]:
        intervals = [reading["interval_99"] for reading in lab["charged_clocks"]]
        assert max(interval[0] for interval in intervals) < min(
            interval[1] for interval in intervals
        )
    phase = receipt["summary"]["held_phase_contrasts"]["upper"]
    assert phase["maximum_lower_bound"] > 0
    return {
        "receipt": path.name,
        "sha256": held.digest(path),
        "owner": receipt["owner"],
        "ports": receipt["ports"],
        "bookings": receipt["bookings"],
        "squared_gap_coefficients": left,
        "held_upper_aperture_contrast_lower_99": phase["maximum_lower_bound"],
    }


def scan(records, topology):
    top = held.Topology.load(topology)
    with records.open("rb") as stream:
        archive = held.RecordArchive(stream)
        arrays, core, core_row, _, _, _ = held.clock_census(top, archive)
    owners = top.owners
    words, banks = arrays["words"], arrays["sign_banks"]
    peers = top.neighbors[core]
    row, slot = np.nonzero((peers > core[:, None]) & (core_row[peers] >= 0))
    left, right = core[row], peers[row, slot]
    reverse = top.reverse_slots[left, slot]
    port_pairs = 12 * top.ports[left, slot].astype(np.int64) + top.ports[right, reverse]
    core_gateways = Counter({name: 0 for name in held.CLASSES})
    for pair, count in enumerate(np.bincount(port_pairs, minlength=144)):
        if count:
            core_gateways[held.orientation(*divmod(pair, 12))] += int(count)
    assert sum(core_gateways.values()) == len(left)
    starts = Counter({outcome: 0 for outcome in OUTCOMES})
    routes_by_gateway = defaultdict(Counter)
    singleton_records = []
    smallest_gap = None
    counts = np.eye(5, dtype=np.int64)
    for node in core:
        word = int(words[core_row[node]])
        if word.bit_count() != 1:
            starts["not_singleton"] += 1
            continue
        port = word.bit_length() - 1
        source = {"owner": str(owners[node]), "port": port}
        singleton_records.append(source)
        slots = np.flatnonzero(top.ports[node] == port)
        if not len(slots):
            source["outcome"] = "no_marked_gateway"
            starts[source["outcome"]] += 1
            continue
        assert len(slots) == 1
        slot = int(slots[0])
        other, back, gateway_ports = held.gateway(top, node, slot)
        source["receiver"] = [str(owners[other]), back]
        if core_row[other] < 0:
            source["outcome"] = "reciprocal_outside_core"
            starts[source["outcome"]] += 1
            continue
        receiver_word = int(words[core_row[other]])
        if (receiver_word >> back) & 1:
            source["outcome"] = "reciprocal_port_marked"
            starts[source["outcome"]] += 1
            continue
        exits = []
        for seam, ports in enumerate(held.law.LABELLING):
            if back in ports:
                last = next(label for label in ports if label != back)
                if not (receiver_word >> last) & 1:
                    exits.append((seam, tuple(ports), last))
        if not exits:
            source["outcome"] = "no_clear_internal_exit"
            starts[source["outcome"]] += 1
            continue

        source["outcome"] = "eligible"
        starts["eligible"] += 1
        gateway_kind = held.orientation(*gateway_ports)
        source["gateway_ports"] = gateway_ports
        gateway_bank = banks[:, core_row[node], 30 + slot]
        reverse = top.reverse_slots[node, slot]
        np.testing.assert_array_equal(
            gateway_bank, banks[:, core_row[other], 30 + reverse]
        )
        gateway_counts = np.minimum(held.POPCOUNT[gateway_bank], 4)
        gateway_occurrences = np.bincount(gateway_counts, minlength=5)
        source["gateway_count_histogram"] = gateway_occurrences.tolist()
        source["exits"] = []
        # The internal pass precedes gateways in each sweep. The second
        # booking of a gateway-to-internal word must be strictly later.
        gateway_indicators = counts[gateway_counts]
        earlier_gateways = np.cumsum(gateway_indicators, axis=0) - gateway_indicators
        for seam, exit_ports, last in exits:
            exit_bank = banks[:, core_row[other], seam]
            exit_counts = np.minimum(held.POPCOUNT[exit_bank], 4)
            exit_occurrences = np.bincount(exit_counts, minlength=5)
            ordered = (earlier_gateways.T @ counts[exit_counts])[1:, 1:]
            assert int(ordered.sum()) <= archive.sweeps * (archive.sweeps - 1) // 2
            exit_kind = held.orientation(*exit_ports)
            tally = routes_by_gateway[gateway_kind, exit_kind]
            tally["paths"] += 1
            tally["paths_with_both_positive_counts"] += int(
                gateway_occurrences[1:].any() and exit_occurrences[1:].any()
            )
            tally["paths_with_chronological_positive_counts"] += int(ordered.any())
            source["exits"].append(
                {
                    "port": last,
                    "native_seam_index": seam,
                    "count_histogram": exit_occurrences.tolist(),
                    "strictly_ordered_positive_count_pairs": ordered.tolist(),
                }
            )
            for first, second in product(SETTINGS, repeat=2):
                left, gap_left = clock_squared(gateway_ports, first)
                right, gap_right = clock_squared(exit_ports, second)
                positive = left != ZERO_CLOCK and right != ZERO_CLOCK
                equal = positive and left == right
                realized = gateway_occurrences[first] > 0 and exit_occurrences[second] > 0
                chronological = int(ordered[first - 1, second - 1])
                for domain, weight in (
                    ("geometry_menu", 1),
                    ("realized_settings", int(realized)),
                    ("ordered_booking_pairs", chronological),
                ):
                    tally[domain] += weight
                    tally[f"{domain}_positive_clock_pairs"] += weight * positive
                    tally[f"{domain}_matching_nonzero_clock_pairs"] += weight * equal
                if chronological and positive and not equal:
                    separation = abs(gap_left - gap_right)
                    if smallest_gap is None or separation < smallest_gap["gap_difference"]:
                        smallest_gap = {
                            "source": [source["owner"], port],
                            "receiver": source["receiver"],
                            "clear_exit": last,
                            "settings": [first, second],
                            "squared_gap_coefficients": [left, right],
                            "gap_difference": separation,
                        }
    assert sum(starts.values()) == archive.owner_count
    assert len(singleton_records) == archive.owner_count - starts["not_singleton"]
    source_info = {
        "records_sha256": held.digest(records),
        "topology_sha256": held.digest(topology),
        "metadata": archive.metadata,
    }
    return {
        "schema": "oph.mamenas-visser.lss202.gateway-clock-match.v1",
        "source": source_info,
        "enrollment": {
            "source": "every reported owner with one marked port",
            "gateway": "marked port with a reported reciprocal owner and clear receiving port",
            "exit": "every clear port connected to the receiving port by an internal seam",
            "clock_reference": "charged adjacent clock gap in radians per booked reference",
            "geometry_menu": "each eligible path crossed with both counts from one through four",
            "realized_settings": "positive clipped counts observed at both contacts on the same tape",
            "ordered_booking_pairs": "gateway sweep strictly before internal exit sweep",
            "equality": "equal nonzero squared clock gaps by exact coefficients in (1, φ)",
            "scope": (
                "The recorded formation visits supply the clock settings. "
                "The same-arrival interferometer is a separate instrument."
            ),
        },
        "summary": {
            "reported_owners": archive.owner_count,
            "sweeps": archive.sweeps,
            "singleton_sources": len(singleton_records),
            "starts_by_outcome": dict(sorted(starts.items())),
            "reciprocal_core_gateways_by_orientation": dict(core_gateways),
            "path_comparisons": [
                {"gateway_orientation": gateway_kind, "internal_orientation": exit_kind, **tally}
                for (gateway_kind, exit_kind), tally in sorted(routes_by_gateway.items())
            ],
            "closest_distinct_positive_clock_pair_in_ordered_tape": smallest_gap,
            "same_cell_sensitivity_control": same_cell_control(source_info),
        },
        "singleton_starts": singleton_records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = scan(args.records, args.topology)
    receipt = HERE / "gateway-clock-match.json"
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        receipt.write_text(payload)
    elif receipt.read_text() != payload:
        raise SystemExit("Gateway clock comparison receipt differs")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
