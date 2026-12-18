"""Home journals: every observer copies its neighbours' public readings until nothing new arrives.

The journal of one observer follows from the contact distances alone: an origin arrives at the version equal to its
distance, through the lowest native slot of a shortest route.
"""

from collections import deque
from operator import index

import numpy as np

UNREACHABLE = 2**32 - 1
NO_PORT = 255
HOME_PORT = 3


def _inputs(ports, loads):
    n = len(ports)
    if not 0 < n < UNREACHABLE or len(loads) != n:
        raise ValueError("Expected one starting reading per native observer")
    loads = [index(value) for value in loads]
    if any(value not in (0, 1, 2) for value in loads):
        raise ValueError("Sharp home reading must be vacant, single or double")
    ports = [sorted((index(slot), index(peer)) for slot, peer in row) for row in ports]
    for i, row in enumerate(ports):
        if (
            len({s for s, _ in row}) != len(row)
            or len({j for _, j in row}) != len(row)
            or any(s not in (0, 1, 2) or not 0 <= j < n or i == j for s, j in row)
        ):
            raise ValueError(f"Invalid enrolled port at owner {i}")
        if any(not any(k == i for _, k in ports[j]) for _, j in row):
            raise ValueError(f"One-ended enrollment at owner {i}")
    peers = [tuple(j for _, j in row) for row in ports]
    return ports, loads, peers


def _distance_row(ports, peers, owner):
    """One BFS. At each radius, queue groups retain the root's native port order.

    Seeding each group by sorted native slot and visiting once breaks every
    equal-length route tie by the lowest first slot. Reversing that route
    gives precisely the supplier version r-1 used at the receiver.
    """
    distances = [UNREACHABLE] * len(ports)
    first_slots = bytearray([NO_PORT]) * len(ports)
    distances[owner], first_slots[owner] = 0, HOME_PORT
    queue = deque()
    for slot, peer in ports[owner]:
        queue.append(peer)
        distances[peer], first_slots[peer] = 1, slot
    while queue:
        here = queue.popleft()
        layer, slot = distances[here] + 1, first_slots[here]
        for peer in peers[here]:
            if distances[peer] == UNREACHABLE:
                distances[peer], first_slots[peer] = layer, slot
                queue.append(peer)
    return np.asarray(distances, dtype="<u4"), np.frombuffer(first_slots, dtype="u1")


def _journal(owner, ports, loads, distances, slots):
    arrivals = distances != UNREACHABLE
    depth = int(distances[arrivals].max())
    groups = [{} for _ in range(depth + 1)]
    for origin in np.flatnonzero(arrivals):
        step, slot = int(distances[origin]), int(slots[origin])
        if step:
            groups[step].setdefault(slot, []).append([int(origin), loads[origin]])
    versions = []
    for step in range(1, depth + 1):
        deliveries = []
        for slot, supplier in ports[owner]:
            readings = groups[step].get(slot)
            if readings:
                deliveries.append(
                    {
                        "port_slot": slot,
                        "supplier": supplier,
                        "supplier_version": step - 1,
                        "readings": readings,
                    }
                )
        versions.append({"version": step, "deliveries": deliveries})
    return {
        "owner": owner,
        "initial_load": loads[owner],
        "productive_updates": depth,
        "seal_version": depth + 1,
        "versions": versions,
    }


def observer_journal(ports, loads, observer):
    """Recover one complete journal without evaluating all other recipients."""
    ports, loads, peers = _inputs(ports, loads)
    owner = index(observer)
    if not 0 <= owner < len(ports):
        raise ValueError("Observer outside the registered graph")
    distances, slots = _distance_row(ports, peers, owner)
    return _journal(owner, ports, loads, distances, slots)
