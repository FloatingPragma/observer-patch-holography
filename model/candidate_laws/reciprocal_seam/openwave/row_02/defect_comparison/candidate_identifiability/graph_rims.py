"""Reconstruct seven tagged enclosures by enumerating native graph polygons."""

import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....row_12.moving_endpoint.read import face as walk_face
from ..catalogue import fetch_checked, sha256 as file_sha256
from ..formation_work import require
from ..inverse_catalogue import material
from ..level202 import CERTIFICATE, MATERIAL
from ..particle_catalogue.transport_topology import reporting_mask
from .tagged_rims import reciprocal_slots


HERE = Path(__file__).resolve().parent


def edges(cycle):
    return list(zip(cycle, cycle[1:] + cycle[:1]))


def canonical_cycle(cycle):
    """Identify the same unoriented polygon under rotation and reversal."""
    index = cycle.index(min(cycle))
    started = list(cycle[index:]) + list(cycle[:index])
    return min(tuple(started), tuple([started[0]] + started[:0:-1]))


def perimeter(faces):
    """Cancel shared edges and verify the residue is one simple oriented loop."""
    counts = Counter(edge for face in faces for edge in edges(face))
    require(max(counts.values()) == 1, "Two faces traverse a shared edge in the same direction.")
    rim = {(a, b) for a, b in counts if (b, a) not in counts}
    successor = dict(rim)
    require(len(successor) == len(rim) == len(set(successor.values())), "Rim has a branch.")
    start = next(iter(successor))
    point = start
    for step in range(1, len(successor) + 1):
        point = successor[point]
        require((point == start) == (step == len(rim)), "Rim did not close in a single loop.")
    return rim


def orient_adjacent(face, oriented_faces):
    shared = {edge for other in oriented_faces for edge in edges(other)}
    for direction in (face, tuple(reversed(face))):
        walked = edges(direction)
        if any((b, a) in shared for a, b in walked) and all(edge not in shared for edge in walked):
            return direction
    raise ValueError("Cannot orient the neighbouring polygon consistently.")


def audit_station(graph, rows, core, keys, station):
    """Use only graph incidence to enumerate the faces. Decode port bytes on the resulting rims."""
    @lru_cache(None)
    def neighbours(a):
        return frozenset(int(b) for b in graph[a] if b < len(rows))

    @lru_cache(None)
    def through_edge(a, b):
        found = set()

        def extend(path):
            last = path[-1]
            if len(path) >= 3 and a in neighbours(last):
                if len(path) in (5, 6):
                    # An induced polygon has no edges between nonconsecutive vertices.
                    has_chord = any(v in neighbours(u) for i, u in enumerate(path)
                                    for j, v in enumerate(path) if j > i + 1
                                    and (i, j) != (0, len(path) - 1))
                    if not has_chord:
                        found.add(canonical_cycle(path))
                return
            if len(path) < 6:
                for neighbour in neighbours(last).difference(path):
                    extend([*path, neighbour])

        extend([a, b])
        require(len(found) == 2, "Expected two independently enumerated polygons at a native edge.")
        return found

    def raw_word(a, b):
        (slot,) = np.flatnonzero(graph[a] == b)
        return int(rows[a, 4 + slot])

    def signed_word(word):
        if word >> 4 != 1:
            return 0
        # In an enrolled strict contact the low nibble records ordered sharp
        # loads (0,2) or (2,0); this table is independent of the contour walker.
        return {2: 1, 8: -1}[word & 15]

    def signed_perimeter(walk):
        total = 0
        remote_total = 0
        for a, b in walk:
            require(core[a] and core[b], "Incomplete reporting coverage.")
            first, second = raw_word(a, b), raw_word(b, a)
            expected_reciprocal = (first & 240) | ((first & 3) << 2) | ((first >> 2) & 3)
            require(second == expected_reciprocal, "Opposite ports do not corroborate the record.")
            total += signed_word(first)
            remote_total -= signed_word(second)
        require(total == remote_total, "The two endpoint decodings disagree on winding.")
        return total

    home = int(np.searchsorted(keys, station))
    require(home < len(keys) and int(keys[home]) == station, "Missing named observer.")
    interior = set().union(*(through_edge(home, peer) for peer in neighbours(home)))
    require(len(interior) == 3, "The native station does not have exactly three incident polygons.")
    # Only the overall sign convention uses native slot order. Polygon discovery
    # and every subsequent orientation use adjacency and shared edges.
    n0, _, n2 = map(int, graph[home])
    (first,) = [face for face in interior
                if {home, n0} in [set(edge) for edge in edges(face)]
                and {home, n2} in [set(edge) for edge in edges(face)]]
    seed = first if (home, n0) in edges(first) else tuple(reversed(first))
    faces = [seed]
    for key in sorted(interior - {first}):
        faces.append(orient_adjacent(key, faces))

    original = perimeter(faces)
    winding = signed_perimeter(original)
    require(winding == sum(signed_perimeter(edges(f)) for f in faces),
            "Direct rim and sum of interior face readings disagree.")
    adjacent = set().union(*(through_edge(a, b) for a, b in original)) - interior
    extensions = []
    for key in sorted(adjacent):
        added = orient_adjacent(key, faces)
        new_winding = signed_perimeter(perimeter([*faces, added]))
        curl = signed_perimeter(edges(added))
        require(new_winding - winding == curl, "Direct enlarged rim differs from the added face.")
        extensions.append(([int(keys[v]) for v in added], new_winding, curl))
    require(len(extensions) == 9, "Unexpected number of distinct one-face extensions.")
    ledger = json.dumps(extensions, separators=(",", ":")).encode()
    changes = Counter(e[2] for e in extensions)
    summary = dict(station=station, face_sizes=sorted(map(len, interior)), winding=winding,
                enlarged_minus_original_counts={str(k): v for k, v in sorted(changes.items())},
                changed_enlargements=len(extensions) - changes[0], total_enlargements=len(extensions),
                oriented_extension_records_sha256=sha256(ledger).hexdigest())
    return summary, {canonical_cycle(ids): added_curl for ids, _, added_curl in extensions}


def turn_walk_extensions(rows, graph, reverse, core, keys, station):
    """Reacquire per-face changes from the registered walker for comparison after enumeration."""
    home = int(np.searchsorted(keys, station))
    counts = {}
    for slot in range(3):
        _, covered, perimeter_edges = walk_face(rows, graph, reverse, core, np.array([home]), np.array([slot]))
        require(covered.all(), "Original face walk lost coverage.")
        for owner, peer, back, _, active in perimeter_edges:
            if active[0] and home not in (owner[0], peer[0]):
                curl, covered, walked = walk_face(rows, graph, reverse, core, peer, back)
                require(covered.all(), "Exterior face walk lost coverage.")
                key = canonical_cycle([int(keys[a[0]]) for a, _, _, _, used in walked if used[0]])
                require(counts.setdefault(key, int(curl[0])) == int(curl[0]), "Inconsistent face repeat.")
    return counts


def measure(caches):
    tagged_path = HERE / "results.json"
    previous_path = HERE / "tagged-rims.json"
    tagged = json.loads(tagged_path.read_bytes())["same_route_replica_property_panels"]
    previous = {r["footprint"]: r for r in json.loads(previous_path.read_bytes())["readings"]}
    native_hashes = {}
    results = []
    for board, cache in caches.items():
        hashes = {}
        graph, rows, keys = material(cache, board, hashes)
        core = reporting_mask(board, cache, graph, hashes).astype(bool, copy=False)
        if board == "l13":
            reverse = reciprocal_slots(graph)
        else:
            name = "reverse.u8"
            hashes[name] = json.loads(CERTIFICATE.read_bytes())["inputs_sha256"][name]
            path = fetch_checked(cache / name, MATERIAL + name, hashes[name])
            reverse = np.memmap(path, mode="r", dtype="u1", shape=(len(rows), 3))
        native_hashes[board] = hashes
        for tagged_stock in tagged:
            if tagged_stock["board"] != board or tagged_stock["archived_branch"] != "lower":
                continue
            footprint = tagged_stock["component_id"]
            source, partner, receiver = tagged_stock["source_partner_receiver_offsets"]
            prior = previous[footprint]
            require(prior["board"] == board and prior["source_partner_receiver_offsets"] == [source, partner, receiver],
                    "The two instruments were applied to different bookings.")
            measured = []
            for station in (source, receiver):
                summary, direct = audit_station(graph, rows, core, keys, station)
                walked = turn_walk_extensions(rows, graph, reverse, core, keys, station)
                require(direct == walked, "Graph enumeration and port walk differ on a named enlarged face.")
                measured.append(summary)
            require([s["winding"] for s in measured] == prior["source_receiver_rim_sums"],
                    "Graph reconstruction differs on an original rim.")
            require([s["changed_enlargements"] == 0 for s in measured] ==
                    prior["source_receiver_preserved_by_all_one_face_enlargements"],
                    "Graph reconstruction differs on a deformation classification.")
            results.append(dict(board=board, footprint=footprint, partner=partner,
                                source=measured[0], receiver=measured[1]))
    require(len(results) == len(previous) == 7, "Incomplete seven-booking comparison.")
    sites = [r[k] for r in results for k in ("source", "receiver")]
    return dict(tagged_panel_sha256=file_sha256(tagged_path), first_audit_sha256=file_sha256(previous_path),
                native_sha256=native_hashes, original_rims=len(sites),
                enlarged_rims=sum(s["total_enlargements"] for s in sites),
                changed_enlarged_rims=sum(s["changed_enlargements"] for s in sites),
                classification_scope="Static signed strict-contact perimeters at both ends of the booked transfer.",
                bookings=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level13-cache", type=Path, required=True)
    parser.add_argument("--level202-cache", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure({"l13": args.level13_cache, "l202": args.level202_cache})
    if args.verify:
        require(result == json.loads((HERE / "graph-rims.json").read_bytes()),
                "The graph-only reconstruction differs from its deposit.")
        print("Verified 14 graph-reconstructed original rims and 126 independently rebuilt enlargements.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
