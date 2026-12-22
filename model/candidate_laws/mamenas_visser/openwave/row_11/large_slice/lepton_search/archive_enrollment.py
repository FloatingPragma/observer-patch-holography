"""Enroll marked donor candidates from the 1,000-sweep observer archive."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_records import (
    RecordArchive,
    open_source,
    read_bytes,
)

from . import measure as native


DISCOVERY = (47, 101, 250, 500)
HELD = (601, 750, 899, 1000)
REQUIRED_COINCIDENCES = 3
RING_BANDS = 8
PER_BAND = 2
HERE = Path(__file__).resolve().parent


def address(topology, node):
    return str(
        int(topology.meta["address_base"])
        + int.from_bytes(topology.address_suffixes[node], "big")
    )


def gateway_records(topology, core_row, words, node, mark):
    marked = None
    collectors = []
    for slot, port in enumerate(topology.ports[node]):
        peer = topology.neighbors[node, slot]
        assert peer >= 0
        peer_row = core_row[peer]
        back = int(topology.ports[peer, topology.reverse_slots[node, slot]])
        geometry = native.orientation(int(port), back)
        receiver_clear = peer_row >= 0 and not (int(words[peer_row]) >> back & 1)
        if port != mark and not receiver_clear:
            continue
        row = {
            "source_port": int(port),
            "receiver": address(topology, peer),
            "receiver_port": back,
            "geometry": geometry,
        }
        if port == mark:
            row["receiver_in_reported_core"] = bool(peer_row >= 0)
            row["receiver_clear"] = bool(receiver_clear)
            marked = row
        else:
            collectors.append(row)
    assert len({item["receiver"] for item in collectors}) == len(collectors)
    return marked, collectors


def station_masks(archive, rows, marked_ports, control_ports):
    """Return one bit per appointment for each observer/station."""
    masks = np.zeros((len(rows), 2, 2), dtype=np.uint8)
    n = archive.owner_count
    template = np.stack((marked_ports, control_ports), axis=1)
    digests = {}
    for shift, sweep in enumerate((*DISCOVERY, *HELD)):
        payload = read_bytes(
            archive.stream, archive.offsets["click_words"] + (sweep - 1) * 4 * n, 4 * n
        )
        digests[str(sweep)] = sha256(payload).hexdigest()
        station_words = np.frombuffer(payload, dtype="<u2").reshape(n, 2)[rows]
        assert np.all(station_words < 4096)
        clicks = (station_words[:, None, :] >> template[:, :, None]) & 1
        masks |= (clicks << shift).astype(np.uint8)
    return masks, digests


def shortlist(donors, outer_radius):
    """Keep two address-ordered witnesses per radial band after both panels pass."""
    chosen = []
    by_band = Counter()
    for donor in donors:
        marked = donor["marked_gateway"]
        if (
            marked is None
            or marked["geometry"] != "nonneighbor"
            or not marked["receiver_clear"]
            or len(donor["clear_gateway_receivers"]) != 2
            or not donor["mark_passes_both_panels"]
        ):
            continue
        band = donor["radius_from_center"] * RING_BANDS // (outer_radius + 1)
        if by_band[band] == PER_BAND:
            continue
        by_band[band] += 1
        chosen.append(donor)
    return chosen


def run(records, topology_path):
    topology = native.Topology.load(topology_path)
    with open_source(records) as stream:
        archive = RecordArchive(stream)
        meta = archive.metadata
        radius = meta["radius"]
        assert (meta["level"], radius, archive.sweeps, meta["arm"]) == (202, 2582, 1000, "native")
        assert topology.digest() == meta["topology_digest"]
        raw_words = read_bytes(stream, archive.offsets["words"], 2 * archive.owner_count)
        assert sha256(raw_words).hexdigest() == meta["records_sha256"]["words"]
        words = np.frombuffer(raw_words, dtype="<u2")
        core = np.flatnonzero(topology.distance <= radius)
        assert len(core) == archive.owner_count == 10_003_960
        assert core[archive.owner_row(int(meta["center"]))] == np.argmin(topology.distance)
        core_row = np.full(len(topology.distance), -1, dtype=np.int32)
        core_row[core] = np.arange(len(core), dtype=np.int32)
        rows = np.flatnonzero(np.bitwise_count(words) == 1)
        marked_ports = np.array([int(words[row]).bit_length() - 1 for row in rows])
        gateways = topology.ports[core[rows]]
        ports = np.arange(12)
        gateway_role = (ports[None, :, None] == gateways[:, None, :]).any(axis=2)
        same_role = gateway_role == gateway_role[np.arange(len(rows)), marked_ports, None]
        same_role[np.arange(len(rows)), marked_ports] = False
        assert same_role.any(axis=1).all()
        control_ports = same_role.argmax(axis=1)
        masks, digests = station_masks(archive, rows, marked_ports, control_ports)

    both = masks[:, :, 0] & masks[:, :, 1]
    discovery_hits = np.bitwise_count(both & 15)
    held_hits = np.bitwise_count(both >> 4)
    confirmed = (discovery_hits >= REQUIRED_COINCIDENCES) & (held_hits >= REQUIRED_COINCIDENCES)
    donors = []
    tally = Counter()
    for i, row in enumerate(rows):
        node = core[row]
        mark = int(marked_ports[i])
        marked, collectors = gateway_records(topology, core_row, words, node, mark)
        donor = {
            "owner": address(topology, node),
            "radius_from_center": int(topology.distance[node]),
            "marked_port": mark,
            "control_port": int(control_ports[i]),
            "marked_gateway": marked,
            "clear_gateway_receivers": collectors,
            "station_masks": masks[i].tolist(),
            "mark_passes_both_panels": bool(confirmed[i, 0]),
        }
        donors.append(donor)
        tally["singleton_donors"] += 1
        tally["marked_port_discovery_pass"] += int(discovery_hits[i, 0] >= REQUIRED_COINCIDENCES)
        tally["marked_port_held_confirmation"] += int(confirmed[i, 0])
        tally["clear_control_confirmation"] += int(confirmed[i, 1])
        tally["two_clear_gateway_receivers"] += int(len(collectors) >= 2)
        if marked and marked["geometry"] == "nonneighbor" and marked["receiver_clear"]:
            tally["marked_nonneighbor_with_clear_receiver"] += 1
            if len(collectors) == 2:
                tally["marked_nonneighbor_with_two_separate_clear_receivers"] += 1
                tally["confirmed_mark_with_three_clear_receivers"] += int(confirmed[i, 0])

    return {
        "schema": "oph.mamenas-visser.lss202.archive-donor-enrollment.v1",
        "archive": records,
        "core_owners": archive.owner_count,
        "topology_digest": meta["topology_digest"],
        "initial_words_sha256": meta["records_sha256"]["words"],
        "click_sweep_sha256": digests,
        "discovery_sweeps": DISCOVERY,
        "held_sweeps": HELD,
        "required_two_station_clicks_per_panel": REQUIRED_COINCIDENCES,
        "station_mask_axes": ["marked_or_clear_control", "station_A_or_B"],
        "control": "lowest clear source port with the same gateway status",
        "tally": dict(tally),
        "shortlist": shortlist(donors, radius),
    }, donors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records")
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    summary, donors = run(args.records, args.topology)
    summary_file = HERE / "archive-enrollment.json"
    donor_file = HERE / "archive-donors.json.gz"
    summary_data = (json.dumps(summary, indent=2) + "\n").encode()
    donor_data = (json.dumps(donors, separators=(",", ":")) + "\n").encode()
    if args.write:
        summary_file.write_bytes(summary_data)
        donor_file.write_bytes(gzip.compress(donor_data, mtime=0))
    elif (
        summary_file.read_bytes() != summary_data
        or gzip.decompress(donor_file.read_bytes()) != donor_data
    ):
        raise SystemExit("Archive candidate enrollment differs")
    print(json.dumps({"tally": summary["tally"], "shortlist_count": len(summary["shortlist"])}, indent=2))


if __name__ == "__main__":
    main()
