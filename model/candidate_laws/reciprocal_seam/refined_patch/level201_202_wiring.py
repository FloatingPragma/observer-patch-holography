"""Compare native radius-eight wiring at the registered Level 202 centre and its parent."""

import argparse
from collections import Counter, deque
from functools import cache
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.level202_gateway import check
from model.experiments.mamenas_visser_formation.sphere_slice import neighborhood


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "runs/level202-r3000/level202-central.json"
RECEIPT = HERE / "level201-202-wiring.json"
RADIUS = 8


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare(material):
    run = json.loads(SOURCE.read_text())
    center = int(run["observer_native_address"])
    ancestor = center // 4
    spec = json.loads((check.HERE / "inputs.json").read_text())
    check.verify_inputs(spec)
    sphere = check.Sphere(spec)
    config = {"root_neighbor": spec["root_neighbors"], "root_reciprocal_slot": spec["root_reverse_slots"]}
    coarse = neighborhood(config, 201, ancestor, RADIUS)
    fine = neighborhood(config, 202, center, RADIUS)

    @cache
    def mouths(level, cell):
        assignment = sphere.assign(level, cell)["possible"]
        require(all(len(v) == 1 for v in assignment), "Unresolved signed angular gateway assignment")
        return tuple(v[0] for v in assignment)

    pairs = {ancestor: center}
    queue = deque([ancestor])
    shifts = Counter()
    directed_inside = 0
    while queue:
        old = queue.popleft()
        new = pairs[old]
        old_mouths, new_mouths = mouths(201, old), mouths(202, new)
        require(set(old_mouths) == set(new_mouths), "Locally accessible port sets differ")
        shift = new_mouths.index(old_mouths[0])
        shifts[shift] += 1
        for i, label in enumerate(old_mouths):
            j = (i + shift) % 3
            require(new_mouths[j] == label, "Local cyclic orders differ")
            a, ai = sphere.peer(201, old, i)
            b, bi = sphere.peer(202, new, j)
            require(mouths(201, a)[ai] == mouths(202, b)[bi], "Peer assigned a different mouth")
            require(coarse.get(a) == fine.get(b), "Disk boundary or distance differs")
            if a in coarse:
                directed_inside += 1
                if a not in pairs:
                    pairs[a] = b
                    queue.append(a)
                require(pairs[a] == b, "Two paths identify different cells")
    require(pairs.keys() == coarse.keys() and set(pairs.values()) == fine.keys(), "Incomplete bijection")

    # A parent-to-child comparison is a refinement map. It differs from
    # holding the disk radius fixed in hops and matching the two port graphs.
    for old in coarse:
        outside = Counter()
        for child in range(4):
            for slot in range(3):
                other = sphere.peer(202, 4 * old + child, slot)[0] // 4
                if other != old:
                    outside[other] += 1
        expected = {sphere.peer(201, old, slot)[0]: 2 for slot in range(3)}
        require(outside == expected, "Unexpected number of fine links across a coarse seam")

    # The chord intervals come from outward-rounded normalized unit-sphere coordinates.
    a, b = sphere.assign(201, ancestor), sphere.assign(202, center)
    old_mouths, new_mouths = mouths(201, ancestor), mouths(202, center)
    scale = 10**48
    for i, label in enumerate(old_mouths):
        low, high = a["chord"][i]
        low2, high2 = b["chord"][new_mouths.index(label)]
        require((2 * scale - 1) * high2 <= scale * low and scale * high <= (2 * scale + 1) * low2,
                "Unit-sphere centre-to-neighbour chord ratio is outside the reported interval")

    report = {"center_202": str(center), "parent_201": str(ancestor), "root_face": center // 4**202,
              "child_digit": center % 4, "radius_hops": RADIUS, "owners_per_disk": len(pairs),
              "three_port_incidences_compared": 3 * len(pairs), "internal_undirected_links": directed_inside // 2,
              "matched_raw_cyclic_shifts": {str(k): v for k, v in sorted(shifts.items())},
              "center_gateway_labels_in_native_slot_order": {"201": list(old_mouths), "202": list(new_mouths)},
              "cross_parent_fine_links_per_coarse_seam": 2,
              "unit_sphere_parent_to_child_central_chord_ratio_bound": "2 +/- 1e-48",
              "selection": "Radius-eight native disks centred on the published radius-3000 slice observer and its Level 201 parent.",
              "scope": "Local geometry and port assignments. Transfer of a measurement also requires corresponding preparations, laws, clocks, detectors and complete causal support."}
    if material is not None:
        report["level202_archive_check"] = archive_check(run, material, fine, sphere, mouths, old_mouths)
    return report


def archive_check(run, folder, disk, sphere, mouths, old_center_mouths):
    # These public arrays are listed by SHA-256 in the Level 202 radius-3000 journal receipt.
    arrays = {"keys.u64": ("<u8", 1), "neighbors.u32": ("<u4", 3), "reverse.u8": ("u1", 3),
              "core-mask.u8": ("u1", 1), "rows.u8": ("u1", 48)}
    data = {}
    for name, (dtype, width) in arrays.items():
        path = folder / name
        with path.open("rb") as stream:
            require(file_digest(stream, "sha256").hexdigest() == run["inputs_sha256"][name],
                    "Unexpected " + name + " digest")
        data[name] = np.memmap(path, dtype=dtype, mode="r", shape=(run["buffered_owners"], width))
    base = int(run["key_offset_base"])
    keys = data["keys.u64"][:, 0]
    booked = 0
    for address in disk:
        offset = np.uint64(address - base)
        index = int(np.searchsorted(keys, offset))
        require(keys[index] == offset and data["core-mask.u8"][index, 0] == 1, "Owner outside certified core")
        for slot in range(3):
            peer, reverse = sphere.peer(202, address, slot)
            stored = data["neighbors.u32"][index, slot]
            require(int(keys[stored]) + base == peer and data["reverse.u8"][index, slot] == reverse,
                    "Archived native link differs")
        row = data["rows.u8"][index]
        if row[22] == 1:
            slot = int(row[23])
            peer, reverse = sphere.peer(202, address, slot)
            require(row[25] == mouths(202, address)[slot] and row[26] == mouths(202, peer)[reverse],
                    "Recorded source or receiving mouth differs")
            booked += 1
    center = int(run["observer_native_address"])
    center_index = int(np.searchsorted(keys, np.uint64(center - base)))
    return {"core_owners": len(disk), "ordered_neighbor_and_reciprocal_slot_pairs": 3 * len(disk),
            "terminal_bookings_with_both_observed_mouths_verified": booked,
            "ingress_priority_control": compare_ingress(run, data, center_index, old_center_mouths, mouths(202, center))}


def compare_ingress(run, data, center, old_mouths, new_mouths):
    """Keep measured enrollments fixed and change only the centre's priority among simultaneous first arrivals."""
    graph, rows = data["neighbors.u32"], data["rows.u8"]
    routes = {}
    for first, other in enumerate(graph[center]):
        if int(rows[center, 4 + first]) >> 4 not in (0, 1):
            continue
        distance = {int(other): 1}
        frontier = deque(distance)
        while frontier:
            cell = frontier.popleft()
            depth = distance[cell]
            routes.setdefault(cell, {})[first] = depth
            if depth == RADIUS:
                continue
            for slot, neighbor in enumerate(graph[cell]):
                if rows[cell, 4 + slot] >> 4 in (0, 1) and neighbor != center and neighbor not in distance:
                    distance[int(neighbor)] = depth + 1
                    frontier.append(int(neighbor))

    journal = SOURCE.parent / run["journal"]
    with journal.open("rb") as stream:
        require(file_digest(stream, "sha256").hexdigest() == run["journal_file_sha256"], "Unexpected central journal")
    with np.load(journal, allow_pickle=False) as pack:
        offsets = np.cumsum(pack["offset_delta"], dtype=np.uint64)
        versions = np.cumsum(pack["version_delta"], dtype=np.int32)
        observed = pack["port_and_load"]
    require(np.count_nonzero(versions <= RADIUS) == 1 + len(routes), "Prefix coverage differs")
    changed, tied = 0, 0
    witness = None
    for owner, candidates in sorted(routes.items()):
        version = min(candidates.values())
        earliest = [slot for slot, d in candidates.items() if d == version]
        offset = data["keys.u64"][owner, 0]
        i = int(np.searchsorted(offsets, offset))
        native = min(earliest)
        require(offsets[i] == offset and versions[i] == version
                and divmod(int(observed[i]), 4) == (native, int(rows[owner, 0])),
                "Origin, first arrival, native ingress or load differs from published journal")
        tied += len(earliest) > 1
        by_parent = min(earliest, key=lambda slot: old_mouths.index(new_mouths[slot]))
        if native != by_parent:
            changed += 1
            if witness is None:
                witness = {"level202_origin_offset": int(offset), "version": version,
                           "observed_gateway_label": new_mouths[native],
                           "gateway_label_using_parent_priority": new_mouths[by_parent]}
    return {"nonlocal_origin_records_verified": len(routes), "equal_depth_ingress_ties": tied,
            "selected_mouth_changed_with_parent_priority": changed, "witness": witness,
            "control": "Measured Level 202 enrollments, loads and first-arrival depths held fixed. Only the receiving centre uses the matched Level 201 raw slot order. This does not simulate a Level 201 preparation."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path, help="Public Level 202 radius-3000 material directory")
    parser.add_argument("--verify", action="store_true", help="Compare every computed field with the registered receipt")
    args = parser.parse_args()
    result = compare(args.material)
    if args.verify:
        reference = json.loads(RECEIPT.read_text())
        if args.material is None:
            reference.pop("level202_archive_check")
        require(result == reference, "Wiring receipt differs")
    print(json.dumps(result, indent=2))
