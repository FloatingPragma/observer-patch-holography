"""Screen the 1,000-sweep archive for a shared nonzero charged clock line."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_records import (
    RecordArchive,
    open_source,
    read_bytes,
)

from ..lepton_search import measure as clocks


WINDOW = 131_072
RECEIPT = Path(__file__).with_name("long-gateway-match.json")


def gateway_counts(topology, core, radius, classes):
    counts = np.zeros(len(clocks.CLASSES), dtype=np.int64)
    for offset in range(0, len(core), WINDOW):
        owners = core[offset : offset + WINDOW]
        peers = topology.neighbors[owners]
        assert np.all(peers >= 0)
        row, slot = np.nonzero(
            (peers > owners[:, None]) & (topology.distance[peers] <= radius)
        )
        target = peers[row, slot]
        back = topology.reverse_slots[owners[row], slot]
        ports = topology.ports[owners[row], slot]
        return_ports = topology.ports[target, back]
        counts += np.bincount(classes[ports, return_ports], minlength=len(counts))
    return {key: int(value) for key, value in zip(clocks.CLASSES, counts, strict=True)}


def shared_line_test(kind):
    """Compare squared gaps and possible integer repeats in the charged sector."""
    enter = [(kind, count) for count in range(1, 5)]
    leave = [(2, count) for count in range(1, 5)]
    matches = []
    rational_squared_gap_pairs = []
    rational_repeat_matches = []
    margin = float("inf")
    for gateway, internal in product(enter, leave):
        a, b = clocks.polynomial(gateway, 1)
        c, d = clocks.polynomial(internal, 1)
        margin = min(margin, abs(clocks.gap(gateway, 1) - clocks.gap(internal, 1)))
        counts = (gateway[1], internal[1])
        if (a, b) == (c, d):
            matches.append(counts)
        if a * d == b * c:
            rational_squared_gap_pairs.append(counts)
            ratio = Fraction(a, c)
            if all(isqrt(n) ** 2 == n for n in (ratio.numerator, ratio.denominator)):
                rational_repeat_matches.append(counts)
    return {
        "pairs": len(enter) * len(leave),
        "exact_single_booking_matches": matches,
        "rational_squared_gap_pairs": rational_squared_gap_pairs,
        "exact_unwrapped_integer_repeat_matches": rational_repeat_matches,
        "closest_single_booking_gap_radians": margin,
    }


def candidate_counts(topology, core, words, classes):
    internal = [[] for _ in range(12)]
    for left, right in clocks.law.LABELLING:
        assert clocks.orientation(left, right) == "neighbor"
        internal[left].append(right)
        internal[right].append(left)

    row_for_owner = np.full(len(topology.distance), -1, dtype=np.int32)
    row_for_owner[core] = np.arange(len(core), dtype=np.int32)
    singleton_rows = np.flatnonzero(np.bitwise_count(words) == 1)
    skipped = Counter()
    gateways = Counter()
    exits = Counter()
    for row in singleton_rows:
        source = core[row]
        port = int(words[row]).bit_length() - 1
        slots = np.flatnonzero(topology.ports[source] == port)
        if not len(slots):
            skipped["mark_on_internal_port"] += 1
            continue
        slot = int(slots[0])
        receiver = topology.neighbors[source, slot]
        receiver_row = row_for_owner[receiver]
        if receiver_row < 0:
            skipped["gateway_leaves_reported_core"] += 1
            continue
        back = topology.reverse_slots[source, slot]
        reentry = int(topology.ports[receiver, back])
        word = int(words[receiver_row])
        if word >> reentry & 1:
            skipped["gateway_receiver_has_mark"] += 1
            continue
        clear_exits = sum((word >> end & 1) == 0 for end in internal[reentry])
        if not clear_exits:
            skipped["no_clear_internal_exit"] += 1
            continue
        kind = clocks.CLASSES[classes[port, reentry]]
        gateways[kind] += 1
        exits[kind] += clear_exits
    assert len(singleton_rows) == sum(skipped.values()) + sum(gateways.values())
    return {
        "singleton_sources": len(singleton_rows),
        "skipped_by_first_failed_condition": dict(skipped),
        "gateways_with_clear_entry_and_clear_internal_exit": dict(gateways),
        "clear_internal_exits_by_gateway_class": dict(exits),
    }


def run(records, topology_path):
    topology = clocks.Topology.load(topology_path)
    with open_source(records) as stream:
        archive = RecordArchive(stream)
        metadata = archive.metadata
        assert (metadata["level"], archive.sweeps, metadata["radius"], metadata["arm"]) == (
            202, 1_000, 2_582, "native"
        )
        assert topology.digest() == metadata["topology_digest"]
        count = archive.owner_count
        raw = read_bytes(stream, archive.offsets["words"], 2 * count)
        assert sha256(raw).hexdigest() == metadata["records_sha256"]["words"]
        center = int(metadata["center"])
        core = np.flatnonzero(topology.distance <= metadata["radius"])
        assert len(core) == count == 10_003_960
        assert core[archive.owner_row(center)] == np.argmin(topology.distance)

    classes = np.array([
        [clocks.CLASSES.index(clocks.orientation(left, right)) for right in range(12)]
        for left in range(12)
    ], dtype=np.uint8)
    gates = gateway_counts(topology, core, metadata["radius"], classes)
    eligible = candidate_counts(topology, core, np.frombuffer(raw, dtype="<u2"), classes)
    return {
        "record_scope": "certified core geometry and recorded initial sector words",
        "center": str(center),
        "level": metadata["level"],
        "sweeps_in_archive": archive.sweeps,
        "core_owners": count,
        "topology_digest": metadata["topology_digest"],
        "sector_words_sha256": metadata["records_sha256"]["words"],
        "sector_word_bytes_read": len(raw),
        "reciprocal_core_gateways_by_class": gates,
        "sector_word_eligibility": eligible,
        "registered_setting_menu_by_nonzero_gateway_clock_geometry": {
            label: shared_line_test(kind)
            for kind, label in enumerate(clocks.CLASSES[:-1])
            if gates[label]
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records")
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.records, args.topology), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(result)
    elif result != RECEIPT.read_text():
        raise SystemExit("The archived gateway screen differs")
    print(result, end="")


if __name__ == "__main__":
    main()
