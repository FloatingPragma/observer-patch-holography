"""Reciprocal Seam v3. Exact asynchronous and distance-compiled observer journals."""

from collections import deque
from hashlib import sha256
from operator import index
from statistics import median
from struct import pack
import sys

import numpy as np

from ..experiments.causal_order import versioned_repair as reference


UNREACHABLE = 2**32 - 1
NO_PORT = 255
HOME_PORT = 3
JOURNAL_ENCODING = "reciprocal-seam-v3-journal-v1"


def native_inputs(graph, reverse, rows):
    """Read the first mutually enrolled sharp home value from both v2 endpoints.

    Accepted input is a complete native sphere, each table indexed by owner.
    An isolated owner contributes its original preparation seal.
    """
    graph, reverse, rows = map(np.asarray, (graph, reverse, rows))
    n = len(rows)
    if (graph.shape != (n, 3) or reverse.shape != (n, 3) or rows.shape != (n, 48)
            or graph.dtype.kind not in "iu" or reverse.dtype.kind not in "iu"
            or rows.dtype != np.uint8 or not 0 < n < UNREACHABLE):
        raise ValueError("Expected complete native adjacency, reciprocal slots and 48-byte records")
    if (np.any(graph >= n) or np.any(graph < 0) or np.any(reverse > 2) or np.any(reverse < 0)
            or np.any(rows[:, 0] > 2)):
        raise ValueError("Invalid native gateway address or sealed home load")
    owners = np.arange(n)[:, None]
    slots = np.arange(3)[None, :]
    if (np.any(graph == owners) or np.any(np.diff(np.sort(graph, axis=1), axis=1) == 0)
            or np.any(graph[graph, reverse] != owners) or np.any(reverse[graph, reverse] != slots)):
        raise ValueError("Native gateways are not distinct reciprocal peers")

    mutual = (((rows[:, 7, None] >> slots) & (rows[graph, 7] >> reverse)) & 1).astype(bool)
    left = rows[:, 4:7]
    right = rows[graph, 4 + reverse]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    decisions = left >> 4
    if (np.any(depth[graph, reverse] != depth) or np.any((depth != 0) != mutual)
            or np.any((right >> 4) != decisions) or np.any(decisions[~mutual] != 3)
            or np.any(decisions[mutual] > 1)):
        raise ValueError("Enrollment, Book depths or joint decisions disagree")
    if (np.any((left[mutual] & 3) != ((right[mutual] >> 2) & 3))
            or np.any(((left[mutual] >> 2) & 3) != (right[mutual] & 3))
            or np.any((left[mutual] & 3) > 2)):
        raise ValueError("Reciprocal observers disagree on their sharp readings")
    sorted_depth = np.sort(depth, axis=1)
    if np.any((np.diff(sorted_depth, axis=1) == 0) & (sorted_depth[:, 1:] > 0)):
        raise ValueError("Enrolled comparisons tied at an owner")
    first = np.argmin(np.where(mutual, depth.astype(np.uint32), UNREACHABLE), axis=1)
    loads = np.where(mutual.any(axis=1), left[np.arange(n), first] & 3, rows[:, 0])
    if np.any(loads != rows[:, 0]):
        raise ValueError("First mutually enrolled reading differs from its preparation")
    ports = [[(slot, int(peer)) for slot, peer in enumerate(graph[i]) if mutual[i, slot]]
             for i in range(n)]
    return ports, loads.tolist()


def _inputs(ports, loads):
    n = len(ports)
    if not 0 < n < UNREACHABLE or len(loads) != n:
        raise ValueError("Expected one starting reading per native observer")
    loads = [index(value) for value in loads]
    if any(value not in (0, 1, 2) for value in loads):
        raise ValueError("Sharp home reading must be vacant, single or double")
    ports = [sorted((index(slot), index(peer)) for slot, peer in row) for row in ports]
    for i, row in enumerate(ports):
        if (len({s for s, _ in row}) != len(row) or len({j for _, j in row}) != len(row)
                or any(s not in (0, 1, 2) or not 0 <= j < n or i == j for s, j in row)):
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


def _asynchronous_row(history, ports, loads, owner):
    """Decode public write/read witnesses into canonical per-origin arrivals."""
    n = len(ports)
    distances = np.full(n, UNREACHABLE, dtype="<u4")
    slots = np.full(n, NO_PORT, dtype="u1")
    distances[owner], slots[owner] = 0, HOME_PORT
    if reference.read(history[0], owner) != loads[owner]:
        raise ValueError("Version zero has an incorrect sharp home reading")
    for step, version in enumerate(history[1:], 1):
        added = 0
        for slot, supplier, parent_step, mask in version.deliveries:
            if (slot, supplier) not in ports[owner] or parent_step != step - 1 or mask & added:
                raise ValueError("Invalid supplier identity, version or repeated arrival")
            added |= mask
            for origin in reference.indices(mask):
                if distances[origin] != UNREACHABLE or reference.read(version, origin) != loads[origin]:
                    raise ValueError("Duplicate or changed origin reading")
                distances[origin], slots[origin] = step, slot
        if not added or added != version.added:
            raise ValueError("Missing actual insertions in a productive version")
    if np.count_nonzero(distances != UNREACHABLE) != history[-1].known.bit_count():
        raise ValueError("Seal catalogue disagrees with its published arrivals")
    return distances, slots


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
                deliveries.append({"port_slot": slot, "supplier": supplier, "supplier_version": step - 1,
                                   "readings": readings})
        versions.append({"version": step, "deliveries": deliveries})
    return {"owner": owner, "initial_load": loads[owner], "productive_updates": depth,
            "seal_version": depth + 1, "versions": versions}


def observer_journal(ports, loads, observer):
    """Recover one complete journal without evaluating all other recipients."""
    ports, loads, peers = _inputs(ports, loads)
    owner = index(observer)
    if not 0 <= owner < len(ports):
        raise ValueError("Observer outside the registered graph")
    distances, slots = _distance_row(ports, peers, owner)
    return _journal(owner, ports, loads, distances, slots)


def simulate(ports, loads, *, observer=None, schedule="distance", on_owner=None):
    """Settle all owners and hash their lossless journal encoding.

    The distance compiler streams one recipient at a time. Any other schedule
    executes the earlier, literal immutable-version repair. The callback is
    called in increasing receiver order with (owner, distance_u32, slot_u8).
    """
    ports, loads, peers = _inputs(ports, loads)
    n = len(ports)
    if observer is not None and not 0 <= index(observer) < n:
        raise ValueError("Observer outside the registered graph")
    if schedule not in ("distance", "ascending", "descending") and not isinstance(schedule, int):
        raise ValueError("Choose distance, ascending, descending, or an integer schedule seed")
    adjacency = np.full((n, 3), -1, dtype="<i8")
    for i, row in enumerate(ports):
        for slot, peer in row:
            adjacency[i, slot] = peer
    digest = sha256(JOURNAL_ENCODING.encode() + b"\0")
    digest.update(pack("<Q", n))
    digest.update(adjacency.tobytes())
    digest.update(bytes(loads))
    result = {"owners": n, "enrolled_seams": sum(map(len, ports)) // 2, "schedule": schedule,
              "journal_encoding": JOURNAL_ENCODING}
    histories = None
    if schedule == "distance":
        result["execution"] = "Distance-compiled normal form of the local versioned repair"
    else:
        result["execution"] = "Asynchronous execution of local versioned repairs through all owner seals"
        limit = getattr(sys, "get_int_max_str_digits", lambda: 0)()
        decimal_digest_fits = not limit or n * 30103 // 100000 + 1 <= limit
        histories, archive_digest, dispatch = reference.run(ports, loads, schedule,
                                                           reference_digest=decimal_digest_fits)
        result["dispatch_sha256"] = dispatch
        if archive_digest is not None:
            result["reference_journal_sha256"] = archive_digest
    updates, component_sizes, visited = [], [], np.zeros(n, dtype=bool)
    memberships = 0
    for owner in range(n):
        if histories is None:
            distances, slots = _distance_row(ports, peers, owner)
        else:
            distances, slots = _asynchronous_row(histories[owner], ports, loads, owner)
        reachable = distances != UNREACHABLE
        population = int(reachable.sum())
        memberships += population
        updates.append(int(distances[reachable].max()))
        if not visited[owner]:
            if np.any(visited & reachable):
                raise ValueError("Closure overlaps an already sealed component")
            visited |= reachable
            component_sizes.append(population)
        digest.update(distances.tobytes())
        digest.update(slots.tobytes())
        if observer == owner:
            result["observer_journal"] = _journal(owner, ports, loads, distances, slots)
        if on_owner is not None:
            on_owner(owner, distances, slots)
    if memberships != sum(count * count for count in component_sizes):
        raise ValueError("Observer origin catalogues do not close on each component")
    result.update(journal_sha256=digest.hexdigest(), component_sizes=sorted(component_sizes),
                  productive_updates=sum(updates), terminal_seals=n, origin_memberships=memberships,
                  local_updates_min_median_max=[min(updates), median(updates), max(updates)])
    return result
