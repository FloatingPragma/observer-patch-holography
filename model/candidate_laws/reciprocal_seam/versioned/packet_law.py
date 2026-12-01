"""First arrivals when an observer broadcasts its oldest queued sharp record."""

from collections import deque
from dataclasses import dataclass

import numpy as np


@dataclass
class PacketJournal:
    # Matrices are indexed by (receiver, origin). Missing entries are -1.
    version: np.ndarray
    ingress: np.ndarray
    load: np.ndarray
    # Entry r-1 gives the origin sent in round r, or -1 for no broadcast.
    broadcasts: list[list[int]]
    # Offline component drain certificate, one quiet comparison after last send.
    quiet_cut: np.ndarray


def packet_journal(peers, loads):
    """Run on a reciprocal three-slot table, with -1 for a closed gateway.

    The row index is the native owner ID on the complete small spheres.
    Each round first freezes the outgoing packets, then records all offers.
    Same-round insertions enter each FIFO in ascending origin-ID order.
    """
    peers = np.asarray(peers)
    loads = np.asarray(loads)
    owners = len(peers)
    if peers.shape != (owners, 3) or peers.dtype.kind not in "iu":
        raise ValueError("expected three integer slots per owner")
    if np.any(peers < -1) or np.any(peers >= owners):
        raise ValueError("invalid peer address")
    if loads.shape != (owners,) or loads.dtype.kind not in "iu" or np.any((loads < 0) | (loads > 2)):
        raise ValueError("expected a sharp load 0, 1 or 2 per owner")

    edges = [
        [(slot, int(peer)) for slot, peer in enumerate(row) if peer >= 0]
        for row in peers
    ]
    for owner, row in enumerate(edges):
        neighbors = {peer for _, peer in row}
        if owner in neighbors or len(neighbors) != len(row):
            raise ValueError("a native gateway must identify a distinct peer")
        if any(owner not in peers[peer] for peer in neighbors):
            raise ValueError("enrolled gateways must be reciprocal")

    version = np.full((owners, owners), -1, dtype=np.int32)
    ingress = np.full((owners, owners), -1, dtype=np.int8)
    load = np.full((owners, owners), -1, dtype=np.int8)
    index = np.arange(owners)
    version[index, index] = 0
    ingress[index, index] = 3
    load[index, index] = loads
    broadcasts = [[] for _ in edges]
    quiet_cut = np.empty(owners, dtype=np.int32)
    queues = [
        deque([(owner, int(loads[owner]))]) if row else deque()
        for owner, row in enumerate(edges)
    ]

    # Component membership controls the recording cut only. The forwarding
    # step uses a local FIFO and the packets offered on enrolled gateways.
    unseen = set(range(owners))
    while unseen:
        seed = unseen.pop()
        component = [seed]
        for owner in component:
            for _, peer in edges[owner]:
                if peer in unseen:
                    unseen.remove(peer)
                    component.append(peer)

        tick = 0
        while True:
            tick += 1
            outgoing = {}
            for owner in component:
                packet = queues[owner].popleft() if queues[owner] else None
                broadcasts[owner].append(-1 if packet is None else packet[0])
                if packet is not None:
                    outgoing[owner] = packet
            if not outgoing:
                quiet_cut[component] = tick
                break

            for owner in component:
                arrivals = []
                for slot, peer in edges[owner]:
                    if peer not in outgoing:
                        continue
                    origin, sharp_load = outgoing[peer]
                    # Slot iteration selects the lowest offering ingress.
                    if version[owner, origin] < 0:
                        version[owner, origin] = tick
                        ingress[owner, origin] = slot
                        load[owner, origin] = sharp_load
                        arrivals.append((origin, sharp_load))
                queues[owner].extend(sorted(arrivals))

    return PacketJournal(version, ingress, load, broadcasts, quiet_cut)


def packet_comparison(peers, loads, receipts):
    """Compare every receiver and origin, including jointly absent records."""
    run = packet_journal(peers, loads)
    receipts = np.asarray(receipts)
    if receipts.shape != run.version.shape or receipts.dtype != np.uint16:
        raise ValueError("expected one uint16 release receipt per ordered pair")
    archive_present = receipts != 65535
    packet_present = run.version >= 0
    both = archive_present & packet_present
    archive_version = (receipts >> 4).astype(np.int32)
    archive_ingress = receipts & 3
    archive_load = (receipts >> 2) & 3
    delay = run.version - archive_version
    changed_ingress = both & (run.ingress != archive_ingress)
    changed_load = both & (run.load != archive_load)
    changed = (archive_present != packet_present) | (both & (delay != 0)) | changed_ingress | changed_load

    witness = None
    if np.any(changed):
        receiver, origin = map(int, np.argwhere(changed)[0])
        witness = {
            "receiver": receiver,
            "origin": origin,
            "archive": None,
            "packet": None,
        }
        if archive_present[receiver, origin]:
            witness["archive"] = {
                "version": int(archive_version[receiver, origin]),
                "ingress": int(archive_ingress[receiver, origin]),
                "load": int(archive_load[receiver, origin]),
            }
        if packet_present[receiver, origin]:
            witness["packet"] = {
                "version": int(run.version[receiver, origin]),
                "ingress": int(run.ingress[receiver, origin]),
                "load": int(run.load[receiver, origin]),
            }

    productive = 0
    empty_before_last_arrival = 0
    premature_readers = 0
    missed_readings = 0
    premature_witness = None
    for receiver, versions in enumerate(run.version):
        distinct = np.unique(versions[versions > 0])
        productive += int(distinct.size)
        if distinct.size:
            empty_before_last_arrival += int(distinct[-1]) - int(distinct.size)
        gaps = np.flatnonzero(distinct != np.arange(1, distinct.size + 1))
        if gaps.size:
            first_gap = int(gaps[0])
            first_quiet = first_gap + 1
            late_count = int(np.count_nonzero(versions > first_quiet))
            premature_readers += 1
            missed_readings += late_count
            if premature_witness is None:
                resumed = int(distinct[first_gap])
                origin = int(np.flatnonzero(versions == resumed)[0])
                premature_witness = {
                    "receiver": receiver,
                    "first_quiet_version": first_quiet,
                    "next_arrival_version": resumed,
                    "origin": origin,
                    "ingress": int(run.ingress[receiver, origin]),
                    "load": int(run.load[receiver, origin]),
                    "missed_remote_readings": late_count,
                }
    comparisons = int(run.quiet_cut.sum())
    return {
        "ordered_pairs": int(receipts.size),
        "self_records": len(loads),
        "present_in_both": int(both.sum()),
        "absent_in_both": int((~archive_present & ~packet_present).sum()),
        "missing_from_packet": int((archive_present & ~packet_present).sum()),
        "spurious_in_packet": int((packet_present & ~archive_present).sum()),
        "changed_loads": int(changed_load.sum()),
        "earlier": int((both & (delay < 0)).sum()),
        "same_version": int((both & (delay == 0)).sum()),
        "later": int((both & (delay > 0)).sum()),
        "maximum_delay": int(delay[both].max()) if both.any() else None,
        "changed_ingress": int(changed_ingress.sum()),
        "changed_first_receipts": int(changed.sum()),
        "first_difference_by_receiver_origin": witness,
        "packet_comparisons_through_component_quiet_cut": comparisons,
        "packet_productive_comparisons": productive,
        "packet_no_arrival_comparisons": comparisons - productive,
        "packet_no_arrival_before_a_later_arrival": empty_before_last_arrival,
        "packet_largest_quiet_cut": int(run.quiet_cut.max()) if len(loads) else None,
        "passive_reader_stopping_at_first_empty": {
            "receivers_missing_later_arrivals": premature_readers,
            "missed_remote_readings": missed_readings,
            "first_receiver_witness": premature_witness,
        },
    }
