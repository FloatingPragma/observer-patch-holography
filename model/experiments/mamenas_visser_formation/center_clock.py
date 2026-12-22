"""Decode the level-202 center's internal material clock in reference visits."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv

from .dynamic_slice import rotation, wide_draws
from .lss202_geometry.topology import Topology
from .lss202_records import RecordArchive


REFERENCE = Path(mv.__file__).with_name("openwave") / "row_11/long_slice/wide_trajectory.npz"
CLOCK_PORT = 0


def trace_angle(block):
    return np.arccos(np.clip((np.trace(block) - 1) / 2, -1, 1))


def decode(records, topology, reference=REFERENCE):
    top = Topology.load(topology)
    owners = top.owners
    center_index = int(np.argmin(top.distance))
    center = owners[center_index]
    gateway_ports = [int(port) for port in top.ports[center_index]]
    if CLOCK_PORT in gateway_ports:
        raise ValueError("The enrolled clock port has to use internal seams only")
    gateways = []
    gateway_pairs = []
    with records.open("rb") as stream:
        archive = RecordArchive(stream)
        if archive.metadata["topology_digest"] != top.digest():
            raise ValueError("The archive and topology have different digests")
        if archive.sweeps < 48:
            raise ValueError("The archive must contain the registered 48-sweep prefix")
        center_row = archive.owner_row(center)
        archive_banks = archive.map_array("sign_banks")
        banks = np.array(archive_banks[:, center_row])
        clicks = np.array(archive.map_array("click_words")[:, center_row])
        sectors = int(archive.map_array("words")[center_row])
        array_hashes = archive.metadata["records_sha256"]
        for slot, port in enumerate(gateway_ports):
            peer = int(top.neighbors[center_index, slot])
            reverse = int(top.reverse_slots[center_index, slot])
            peer_port = int(top.ports[peer, reverse])
            peer_row = archive.owner_row(owners[peer])
            np.testing.assert_array_equal(banks[:, 30 + slot], archive_banks[:, peer_row, 30 + reverse])
            pair = (port, peer_port) if center_index < peer else (peer_port, port)
            gateway_pairs.append(pair)
            gateways.append({"slot": slot, "center_port": port, "peer_port": peer_port,
                             "compared_banks": len(banks)})
        del archive_banks

    with np.load(reference, allow_pickle=False) as ref:
        ref_row = list(map(int, ref["owners"])).index(center)
        ref_banks = ref["sign_banks"][:, ref_row]
        ref_clicks = ref["click_words"][:, ref_row]
        ref_sweeps = len(ref_banks)
        if not 48 <= ref_sweeps <= len(banks):
            raise ValueError("The independent reference must cover a registered archive prefix")
        np.testing.assert_equal(sectors, ref["words"][ref_row])
        np.testing.assert_array_equal(banks[:ref_sweeps], ref_banks)
        np.testing.assert_array_equal(clicks[:ref_sweeps], ref_clicks)

    counts = np.array([[min(int(bank).bit_count(), 4) for bank in row] for row in banks])
    normalized_angles = np.sqrt((np.arange(5) / 2) * (4 + np.arange(5) / 2) / 12)
    first_internal = next(seam for seam in mv.LABELLING if CLOCK_PORT in seam)
    full_turn = rotation(*first_internal, 4).real
    triplets = (slice(0, 3), slice(3, 6))
    anchors = np.array([trace_angle(full_turn[block, block]) for block in triplets])
    port_counts = np.zeros(5, dtype=int)
    all_ports = np.zeros(12)
    hand_visits = np.zeros(2)
    recorded_replay = []
    cumulative = np.tile(np.eye(3), (12, 1, 1))
    draw = wide_draws(202)
    checkpoints = []
    for sweep, row in enumerate(counts):
        internal_order = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for seam in (*internal_order, 30, 31, 32):
            count = int(row[seam])
            if seam < 30:
                pair = visits = mv.LABELLING[seam]
                for port in visits:
                    all_ports[port] += normalized_angles[count]
            else:
                pair = gateway_pairs[seam - 30]
                visits = (gateway_ports[seam - 30],)
            if not count:
                if seam < 30 and CLOCK_PORT in visits:
                    port_counts[0] += 1
                continue
            turn = rotation(*pair, count).real
            if seam < 30 and CLOCK_PORT in visits:
                port_counts[count] += 1
                angle = np.array([trace_angle(turn[block, block]) for block in triplets])
                np.testing.assert_allclose(angle / anchors, normalized_angles[count], atol=1e-12, rtol=0)
                hand_visits += angle / anchors
            for port in visits:
                sector = triplets[(sectors >> port) & 1]
                cumulative[port] = turn[sector, sector] @ cumulative[port]
        probabilities = np.clip(1 - cumulative[:, 0, 0] ** 2, 0, 1)
        uniforms = draw(sweep, 2, 0, (center,), 24).reshape(2, 12)
        recorded_replay.append((uniforms < probabilities) @ (1 << np.arange(12)))
        checkpoints.append(round(float(all_ports[CLOCK_PORT]), 9))
    np.testing.assert_array_equal(recorded_replay, clicks)
    np.testing.assert_allclose(hand_visits, all_ports[CLOCK_PORT], atol=1e-10, rtol=0)

    return {
        "owner": str(center),
        "sector_word": sectors,
        "topology_digest": top.digest(),
        "source_array_hashes": array_hashes,
        "independent_reference_sha256": hashlib.sha256(reference.read_bytes()).hexdigest(),
        "internal_banks": len(banks) * 30,
        "gateways": gateways,
        "reader_bits_replayed": clicks.size * 12,
        "clock_port": CLOCK_PORT,
        "clock_count_distribution": port_counts.tolist(),
        "port_reference_visits": all_ports.round(9).tolist(),
        "clock_port_reference_visits_by_sweep": checkpoints,
        "clock_port_triplet_checks": hand_visits.round(9).tolist(),
        "reference_setting": "internal seam, eight shots, at least four negatives",
        "clock_scope": "theorem-decoded internal material visits on the fixed public bookings",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--reference", type=Path, default=REFERENCE)
    args = parser.parse_args()
    print(json.dumps(decode(args.records, args.topology, args.reference), indent=2))


if __name__ == "__main__":
    main()
