"""Home journals: every observer copies its neighbours' public readings until nothing new arrives.

The same journals follow from any order of service and from contact distances alone.
"""

import json
import sys
from collections import deque
from dataclasses import dataclass
from hashlib import sha256
from operator import index
from random import Random
from statistics import median
from struct import pack

import numpy as np

UNREACHABLE = 2**32 - 1
NO_PORT = 255
HOME_PORT = 3
# Format tag hashed into every published journal digest.
JOURNAL_ENCODING = "reciprocal-seam-v3-journal-v1"


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


@dataclass(frozen=True)
class Version:
    known: int
    added: int
    one: int
    two: int
    # Each tuple names an actual supplier port, owner, version and selected origins.
    deliveries: tuple


def read(version, origin):
    tag = 1 << origin
    if not version.known & tag:
        raise ValueError("Observer has not received this reading")
    return int(bool(version.one & tag)) + 2 * int(bool(version.two & tag))


def run(ports, loads, order, *, reference_digest=True):
    """Serve ready homes in any order. Each new version reads the neighbours' previous versions."""
    n = len(ports)
    histories = [
        [Version(1 << i, 1 << i, (1 << i) if v == 1 else 0, (1 << i) if v == 2 else 0, ())]
        for i, v in enumerate(loads)
    ]
    sealed = set()
    ready = set(range(n))
    dispatched = sha256()
    rng = Random(order)
    while ready:
        if order == "ascending":
            owner = min(ready)
        elif order == "descending":
            owner = max(ready)
        else:
            owner = rng.choice(sorted(ready))
        ready.remove(owner)
        step = len(histories[owner])
        previous = histories[owner][-1]
        known, one, two = previous.known, previous.one, previous.two
        deliveries = []
        for slot, peer in ports[owner]:
            version = min(step - 1, len(histories[peer]) - 1)
            if version != step - 1 and peer not in sealed:
                raise ValueError("A home was served before its neighbour's version existed")
            incoming = histories[peer][version]
            added = incoming.known & ~known
            if added:
                deliveries.append((slot, peer, version, added))
                known |= added
                one |= incoming.one & added
                two |= incoming.two & added
        if known == previous.known:
            sealed.add(owner)
        else:
            histories[owner].append(
                Version(known, known ^ previous.known, one, two, tuple(deliveries))
            )
        dispatched.update(f"{owner}/{step};".encode())
        for candidate in [owner, *(peer for _, peer in ports[owner])]:
            if candidate in sealed:
                continue
            required = len(histories[candidate]) - 1
            if all(
                len(histories[peer]) > required or peer in sealed for _, peer in ports[candidate]
            ):
                ready.add(candidate)
    if len(sealed) != n:
        raise ValueError("Incomplete closure")
    # Large encodings can hash the same journals directly from their binary
    # fields without converting whole bit masks into decimals.
    if not reference_digest:
        return histories, None, dispatched.hexdigest()
    digest = sha256(json.dumps(loads).encode())
    for owner, records in enumerate(histories):
        for step, record in enumerate(records):
            digest.update(
                json.dumps(
                    [
                        owner,
                        step,
                        record.known,
                        record.added,
                        record.one,
                        record.two,
                        record.deliveries,
                    ]
                ).encode()
            )
        digest.update(f"seal/{owner}/{len(records)};".encode())
    return histories, digest.hexdigest(), dispatched.hexdigest()


def native_inputs(graph, reverse, rows):
    """Read the first mutually enrolled sharp home value from both endpoints.

    Accepted input is a complete native sphere, each table indexed by owner.
    An isolated owner contributes its original preparation seal.
    """
    graph, reverse, rows = map(np.asarray, (graph, reverse, rows))
    n = len(rows)
    if (
        graph.shape != (n, 3)
        or reverse.shape != (n, 3)
        or rows.shape != (n, 48)
        or graph.dtype.kind not in "iu"
        or reverse.dtype.kind not in "iu"
        or rows.dtype != np.uint8
        or not 0 < n < UNREACHABLE
    ):
        raise ValueError("Expected complete native adjacency, reciprocal slots and 48-byte records")
    if (
        np.any(graph >= n)
        or np.any(graph < 0)
        or np.any(reverse > 2)
        or np.any(reverse < 0)
        or np.any(rows[:, 0] > 2)
    ):
        raise ValueError("Invalid native gateway address or sealed home load")
    owners = np.arange(n)[:, None]
    slots = np.arange(3)[None, :]
    if (
        np.any(graph == owners)
        or np.any(np.diff(np.sort(graph, axis=1), axis=1) == 0)
        or np.any(graph[graph, reverse] != owners)
        or np.any(reverse[graph, reverse] != slots)
    ):
        raise ValueError("Native gateways are not distinct reciprocal peers")

    mutual = (((rows[:, 7, None] >> slots) & (rows[graph, 7] >> reverse)) & 1).astype(bool)
    left = rows[:, 4:7]
    right = rows[graph, 4 + reverse]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    decisions = left >> 4
    if (
        np.any(depth[graph, reverse] != depth)
        or np.any((depth != 0) != mutual)
        or np.any((right >> 4) != decisions)
        or np.any(decisions[~mutual] != 3)
        or np.any(decisions[mutual] > 1)
    ):
        raise ValueError("Enrollment, Book depths or joint decisions disagree")
    if (
        np.any((left[mutual] & 3) != ((right[mutual] >> 2) & 3))
        or np.any(((left[mutual] >> 2) & 3) != (right[mutual] & 3))
        or np.any((left[mutual] & 3) > 2)
    ):
        raise ValueError("Reciprocal observers disagree on their sharp readings")
    sorted_depth = np.sort(depth, axis=1)
    if np.any((np.diff(sorted_depth, axis=1) == 0) & (sorted_depth[:, 1:] > 0)):
        raise ValueError("Enrolled comparisons tied at an owner")
    first = np.argmin(np.where(mutual, depth.astype(np.uint32), UNREACHABLE), axis=1)
    loads = np.where(mutual.any(axis=1), left[np.arange(n), first] & 3, rows[:, 0])
    if np.any(loads != rows[:, 0]):
        raise ValueError("First mutually enrolled reading differs from its preparation")
    ports = [
        [(slot, int(peer)) for slot, peer in enumerate(graph[i]) if mutual[i, slot]]
        for i in range(n)
    ]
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


def _asynchronous_row(history, ports, loads, owner):
    """Decode public write/read witnesses into canonical per-origin arrivals."""
    n = len(ports)
    distances = np.full(n, UNREACHABLE, dtype="<u4")
    slots = np.full(n, NO_PORT, dtype="u1")
    distances[owner], slots[owner] = 0, HOME_PORT
    if read(history[0], owner) != loads[owner]:
        raise ValueError("Version zero has an incorrect sharp home reading")
    for step, version in enumerate(history[1:], 1):
        added = 0
        for slot, supplier, parent_step, mask in version.deliveries:
            if (slot, supplier) not in ports[owner] or parent_step != step - 1 or mask & added:
                raise ValueError("Invalid supplier identity, version or repeated arrival")
            added |= mask
            for origin in indices(mask):
                if distances[origin] != UNREACHABLE or read(version, origin) != loads[origin]:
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


def simulate(ports, loads, *, observer=None, schedule="distance", on_owner=None):
    """Settle all owners and hash their lossless journal encoding.

    The distance compiler streams one recipient at a time. Any other schedule
    executes the versioned repair literally. The callback is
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
    result = {
        "owners": n,
        "enrolled_seams": sum(map(len, ports)) // 2,
        "schedule": schedule,
        "journal_encoding": JOURNAL_ENCODING,
    }
    histories = None
    if schedule == "distance":
        result["execution"] = "Distance-compiled normal form of the local versioned repair"
    else:
        result["execution"] = (
            "Asynchronous execution of local versioned repairs through all owner seals"
        )
        limit = getattr(sys, "get_int_max_str_digits", lambda: 0)()
        decimal_digest_fits = not limit or n * 30103 // 100000 + 1 <= limit
        histories, archive_digest, dispatch = run(
            ports, loads, schedule, reference_digest=decimal_digest_fits
        )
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
    result.update(
        journal_sha256=digest.hexdigest(),
        component_sizes=sorted(component_sizes),
        productive_updates=sum(updates),
        terminal_seals=n,
        origin_memberships=memberships,
        local_updates_min_median_max=[min(updates), median(updates), max(updates)],
    )
    return result
