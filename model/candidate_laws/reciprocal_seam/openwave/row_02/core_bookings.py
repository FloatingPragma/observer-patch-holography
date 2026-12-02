"""Locate two separated Level 202 formations from primary contact records."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_30.cross_level import RUNS, level202_rows, require
from ...v3.thermal_probes.work.work_probe import observed


HERE = Path(__file__).resolve().parent
INPUT = RUNS / "level202-r3000/level202-central.json"
INPUT_SHA256 = "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac"
SOURCE_RADIUS = 64
ASSAY_RADIUS = 8


def layers(reader, origins, radius):
    """Breadth-first layers on all native links, including unenrolled links."""
    shell = set(origins)
    visited = set(shell)
    yield shell
    for _ in range(radius):
        shell = {peer for owner in shell for peer in reader(owner)[0]} - visited
        visited.update(shell)
        yield shell


def select(material):
    require(sha256(INPUT.read_bytes()).hexdigest() == INPUT_SHA256, "Run receipt differs")
    receipt = json.loads(INPUT.read_text())
    by_offset = level202_rows(material, receipt)

    def reader(offset):
        # Match the archive key dtype so each binary search operates on its memory map.
        return by_offset(np.uint64(offset))

    history = observed(reader)
    center = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    owners = set.union(*layers(reader, [center], SOURCE_RADIUS))
    formations, eligible = 0, []
    for owner in sorted(owners):
        contacts = history(owner)[2]
        for rank, peer, own, other, decision in contacts:
            if decision != 1 or peer <= owner or peer not in owners:
                continue
            formations += 1
            later = []
            for endpoint in (owner, peer):
                subsequent = [event for event in history(endpoint)[2] if event[0] > rank]
                require(all(e[2] == 1 and e[4] == 0 for e in subsequent), "Later contact differs")
                later.append([{"peer_offset": other_site, "rank": depth, "own_load": q,
                               "peer_load": p, "decision": "quiet"}
                              for depth, other_site, q, p, _ in subsequent])
            if all(len(events) == 2 for events in later):
                eligible.append({
                    "endpoints": [owner, peer], "formation_rank": rank,
                    "formation_loads": [own, other], "later_contacts_by_endpoint": later,
                })
    require(len(eligible) >= 2, "Insufficient four-contact formations")
    eligible.sort(key=lambda e: e["endpoints"])
    selected = [eligible[0], eligible[-1]]
    first, second = [row["endpoints"] for row in selected]
    # Both enclosed edges have an all-gateway path through the centre of length <= 128.
    separation = next(i for i, shell in enumerate(layers(reader, first, 2 * SOURCE_RADIUS))
                      if shell.intersection(second))
    supports = [set.union(*layers(reader, edge, ASSAY_RADIUS)) for edge in (first, second)]
    # Certify both neighborhoods and their complete outgoing links within the stored core.
    cross_links = 0
    for side, support in enumerate(supports):
        for site in support:
            peers, row = reader(site)
            require(row[47] == 1, "Uncertified assay site")
            for peer in peers:
                back, peer_row = reader(peer)
                require(site in back and peer_row[47] == 1, "Uncertified assay boundary")
                if side == 0 and peer in supports[1]:
                    cross_links += 1
    require(supports[0].isdisjoint(supports[1]) and cross_links == 0,
            "Proposed local assay supports overlap or share a gateway")
    return {
        "release": receipt["release"], "level": 202, "seed": receipt["base_seed"],
        "run_receipt_sha256": INPUT_SHA256,
        "input_sha256": {k: receipt["inputs_sha256"][k]
                         for k in ("rows.u8", "neighbors.u32", "core-mask.u8", "keys.u64")},
        "native_address_offset_base": receipt["key_offset_base"], "center_offset": center,
        "source_radius_all_gateways": SOURCE_RADIUS, "stations_in_source_ball": len(owners),
        "internal_strict_formations": formations, "four_quiet_contact_formations": len(eligible),
        "selection": "Take the lexicographically first and last ascending endpoint pairs among all enclosed strict formations with two subsequent quiet services at each endpoint. Only geometry and primary contact records enter.",
        "candidate_and_herald": "In each pair the lower offset is the proposed weighed endpoint, the higher offset the herald station.",
        "selected_pairs": selected, "shortest_all_gateway_distance_between_pairs": separation,
        "local_assay_radius_all_gateways": ASSAY_RADIUS,
        "stations_in_assay_supports": list(map(len, supports)),
        "stations_in_both_supports": len(supports[0] & supports[1]),
        "gateways_between_supports": cross_links,
        "scope": "Counts and separation apply to the certified archive geometry. Physical support of a work readout, proper distance and rest energy require measurements.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    measured = select(args.material)
    if args.verify:
        require(measured == json.loads((HERE / "core-bookings.json").read_text()), "Receipt differs")
        print("Verified both Level 202 formations and their local assay neighborhoods")
    else:
        print(json.dumps(measured, indent=2))
