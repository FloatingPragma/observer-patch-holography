"""Read signed face and enclosing station contours at every archived formed third delivery.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256 as sha256_bytes
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..catalogue import catalogue_inputs, seam_columns, sha256, fetch_checked
from ..formation_work import require
from ..inverse_catalogue import linked_receipts, material
from ..level13 import IDENTITY
from ..level202 import CERTIFICATE_SHA, original_certificate, MATERIAL

HERE = Path(__file__).resolve().parent
TABLE = "transport-topology.csv.gz"
REPORT = "transport-topology.json"
from model.candidate_laws.reciprocal_seam_history.source import verified_blob
KERNEL_SHA = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"
FIELDS = (
    "board", "component_id", "source_offset", "partner_offset", "receiver_offset",
    "source_left_face", "source_left_curl", "source_right_face", "source_right_curl",
    "receiver_face_0", "receiver_curl_0", "receiver_face_1", "receiver_curl_1",
    "receiver_face_2", "receiver_curl_2", "covered_faces", "shared_nonzero_faces",
    "distinct_nonzero_faces", "matching_distinct_faces", "matching_exact_distinct_faces",
    "distinct_same_component_faces", "distinct_outside_component_faces", "outcome",
    "source_star_sum", "receiver_star_sum", "star_comparison",
)


def reporting_mask(board, cache, graph, hashes):
    if board == "l13":
        # Distances up to eight rings from the ordinal-shard exterior are censored.
        n = len(graph)
        indices = np.minimum(graph, n)
        core = np.ones(n + 1, dtype=bool)
        core[n] = False
        for _ in range(8):
            core[:n] = core[indices].all(axis=1)
        require(core.sum() == 1024144, "Level 13 reporting core differs")
        return core[:n]
    name = "core-mask.u8"
    hashes[name] = original_certificate()["inputs_sha256"][name]
    path = fetch_checked(cache / name, MATERIAL + name, hashes[name])
    core = np.memmap(path, mode="r", dtype="u1", shape=(len(graph),))
    require(np.count_nonzero(core) == 13504501, "Level 202 reporting core differs")
    return core


def read_stars(stations, graph, rows, keys, core):
    """Walk three closed faces in native slot order. Independently omit the radial seams
    to read the outer perimeter. A missing reporting observer censors its entire face."""
    start = np.repeat(stations, 3)
    first_port = np.tile(np.arange(3), len(stations))
    owner, port = start.copy(), first_port.copy()
    anchors = 3 * keys[owner].astype(np.int64) + port
    sums = np.zeros_like(port)
    exterior = np.zeros_like(port)
    covered = np.zeros(len(start), dtype=bool)
    active = np.arange(len(start))
    require(core[start] != 0, "Station outside its reporting core")
    for step in range(1, 7):
        peer = graph[owner[active], port[active]]
        valid = peer < len(core)
        active, peer = active[valid], peer[valid]
        valid = core[peer] != 0
        active, peer = active[valid], peer[valid]
        current, outgoing = owner[active], port[active]
        reverse = graph[peer] == current[:, None]
        require(reverse.sum(axis=1) == 1, "No unique reciprocal native port")
        back = reverse.argmax(axis=1)
        a = rows[current, 4 + outgoing].astype(int)
        b = rows[peer, 4 + back].astype(int)
        require((a >> 4 == b >> 4) & ((a & 3) == (b >> 2 & 3)) &
                ((a >> 2 & 3) == (b & 3)), "Opposite seam measurements disagree")
        increment = np.where(a >> 4 == 1, ((a & 3) - (a >> 2 & 3)) // 2, 0)
        require(np.abs(increment[a >> 4 == 1]) == 1, "Invalid strict increment")
        anchors[active] = np.minimum(anchors[active], 3 * keys[current].astype(np.int64) + outgoing)
        sums[active] += increment
        exterior[active] += increment * ((current != start[active]) & (peer != start[active]))
        owner[active], port[active] = peer, (back + 1) % 3
        closed = (owner[active] == start[active]) & (port[active] == first_port[active])
        require(step in (5, 6) or not closed.any(), "Unexpected short native contour")
        covered[active[closed]] = True
        active = active[~closed]
    require(len(active) == 0, "Native face failed to close in six steps")
    faces = anchors.reshape(-1, 3)
    curls = sums.reshape(-1, 3)
    seen = covered.reshape(-1, 3)
    complete = seen.all(axis=1)
    require(np.diff(np.sort(faces[complete], axis=1), axis=1) > 0, "Duplicate native face")
    perimeter = exterior.reshape(-1, 3).sum(axis=1)
    require(perimeter[complete] == curls[complete].sum(axis=1),
            "Outer perimeter differs from the sum of incident face readings")
    return faces, curls, seen, perimeter


def classify(source, receiving, component_faces):
    """Split nonzero receiver readings by physical face ID before comparing signed values."""
    source_values = set(source.values()) - {0}
    nonzero = {key: value for key, value in receiving if value}
    distinct = {key: value for key, value in nonzero.items() if key not in source}
    shared = len(nonzero) - len(distinct)
    exact = sum(value in source_values for value in distinct.values())
    matches = sum(any(s * value > 0 for s in source_values) for value in distinct.values())
    same_component = sum(key in component_faces for key in distinct)
    if not source_values:
        outcome = "source_quiet"
    elif not nonzero:
        outcome = "receiver_quiet"
    elif not distinct:
        outcome = "shared_only"
    elif matches:
        outcome = "distinct_sign_match"
    else:
        outcome = "distinct_nonmatching"
    return (shared, len(distinct), matches, exact, same_component,
            len(distinct) - same_component, outcome)


def compare_star(a, b):
    if a is None or b is None:
        return "coverage_partial"
    if a == b:
        return "same_nonzero" if a else "zero_at_both"
    if not b:
        return "lost"
    if not a:
        return "appeared"
    return "different_nonzero"


def archive_coverage(board, graph, rows, core, booked, seam_count):
    """Account for other detector preparations and bookings in the same reporting region."""
    counts = Counter()
    labels = ("vacant_or_double", "prepared_choi_stock", "formed_weak_half")
    for start in range(0, len(rows), 200000):
        sites = np.flatnonzero(core[start:start + 200000]) + start
        kind = rows[sites, 2]
        require(kind <= 2, "Unknown material preparation")
        for value, name in enumerate(labels):
            counts[name + "_station_records"] += int(np.count_nonzero(kind == value))
        active = sites[rows[sites, 22] == 1]
        receiver = graph[active, rows[active, 23]]
        seen = receiver < len(core)
        seen[seen] = core[receiver[seen]] != 0
        held = rows[active, 2] == 1
        counts["prepared_choi_acquisitions_source_in_core"] += int(held.sum())
        counts["prepared_choi_acquisitions_source_and_receiver_in_core"] += int((held & seen).sum())
        formed = active[~held]
        require(rows[formed, 2] == 2, "Unexpected acquired payload")
        partner = graph[formed, rows[formed, 3]]
        partner_seen = partner < len(core)
        partner_seen[partner_seen] = core[partner[partner_seen]] != 0
        in_core = partner_seen & seen[~held]
        same = partner == receiver[~held]
        counts["formed_acquisitions_source_in_core"] += len(formed)
        counts["formed_acquisitions_one_or_more_participants_outside_core"] += int((~in_core).sum())
        counts["formed_booked_back_to_original_partner_all_in_core"] += int((in_core & same).sum())
        counts["formed_booked_to_distinct_third_all_in_core"] += int((in_core & ~same).sum())
    excluded = {"l13": (177, 30), "l202": (555, 87)}[board]
    counts["participating_owners"] = int(np.count_nonzero(core))
    counts["native_owners_in_local_input_including_exterior"] = len(rows)
    counts["complete_component_strict_seams"] = seam_count
    counts["boundary_truncated_components_in_signed_seam_census"] = excluded[0]
    counts["distinct_third_excluded_incomplete_footprint"] = counts["formed_booked_to_distinct_third_all_in_core"] - booked
    require(counts["distinct_third_excluded_incomplete_footprint"] == excluded[1],
            "Archived coverage differs from published signed-seam census")
    return dict(sorted(counts.items()))


def board_audit(board, cache, writer):
    _, seam_file, hashes = catalogue_inputs(cache, board)
    if board == "l13":
        digest = sha256(IDENTITY)
        require(digest == "c727c9448691c436977623859f26af357d9dc4b10240fb2cfd160d21027393ad", "Changed Level 13 input")
        hashes[IDENTITY.name] = digest
    else:
        original_certificate()  # Authenticates the registered bytes before reading native input.
        hashes["level202-central.json"] = CERTIFICATE_SHA
    event_file = linked_receipts(cache, board)
    hashes[event_file.name] = sha256(event_file)
    with gzip.open(event_file, "rt", newline="") as f:
        events = list(csv.DictReader(f))
    seams = seam_columns(seam_file)
    graph, rows, keys = material(cache, board, hashes)
    core = reporting_mask(board, cache, graph, hashes)
    offsets = {k: np.array([int(r[k]) for r in events], dtype=np.int64)
               for k in ("source_offset", "partner_offset", "receiver_offset")}
    stations = {k: np.searchsorted(keys, v) for k, v in offsets.items()}
    for k, v in stations.items():
        require(np.all(v < len(keys)) and np.array_equal(keys[v], offsets[k]), "Missing " + k)
        require(core[v] != 0, "Non-reporting " + k)
    source, partner, receiver = (stations[k] for k in offsets)
    original = rows[source, 3].astype(int)
    route = rows[source, 23].astype(int)
    arrival = np.array([int(r["receiver_slot"]) for r in events])
    require((rows[source, 2] == 2) & (rows[source, 22] == 1) & (partner != receiver),
            "Original source lacks a distinct formed booking")
    require((graph[source, original] == partner) & (graph[source, route] == receiver) &
            (graph[receiver, arrival] == source), "Archive booking does not reconstruct")
    payload = 16 + 2 * (rows[source, 35] & 1) + (rows[source, 36] & 1)
    require((rows[receiver, 37 + arrival] == payload) &
            (payload == [int(r["incoming_byte"]) for r in events]) &
            (rows[source, 36] % 2 == [int(r["corrected_active"]) for r in events]) &
            (rows[partner, 45] == rows[source, 34] // 4) &
            (rows[partner, 46] == (rows[source, 35] >> 1) + 2 * (rows[source, 36] >> 1)),
            "Received copy or held partner differs")
    native_axes = np.asarray(["X", "Y", "Z"])[rows[source, 34] % 4]
    require(native_axes == [r["active_axis"] for r in events], "Corroborating sender axis differs")
    require(len(np.unique(receiver)) == len(events), "Duplicate receiving observer")

    starts = 3 * seams["first_offset"] + seams["first_slot"]
    order = np.argsort(starts)
    wanted = 3 * offsets["source_offset"] + original
    pos = np.searchsorted(starts[order], wanted)
    require(np.all(pos < len(starts)) and np.array_equal(starts[order[pos]], wanted),
            "Tagged formation missing from complete components")
    forming = seams[order[pos]]
    require((forming["component_id"] == [int(r["component_id"]) for r in events]) &
            (forming["second_offset"] == offsets["partner_offset"]), "Wrong original component")
    src_ids, src_curls, src_seen, src_perimeter = read_stars(source, graph, rows, keys, core)
    dest_ids, dest_curls, dest_seen, dest_perimeter = read_stars(receiver, graph, rows, keys, core)
    event_index = np.arange(len(events))
    for side, slot in (("left", original), ("right", (original + 1) % 3)):
        require(src_seen[event_index, slot] &
                (src_ids[event_index, slot] == forming[side + "_face_id"]) &
                (src_curls[event_index, slot] == forming[side + "_curl"]),
                "Source face walk differs from the published marked face")

    footprint_ids = set(map(int, forming["component_id"]))
    component_faces = {cid: set() for cid in footprint_ids}
    for mark in seams[np.isin(seams["component_id"], list(footprint_ids))]:
        component_faces[int(mark["component_id"])].update((int(mark["left_face_id"]), int(mark["right_face_id"])))
    results, enclosing, weak_lower, examples = Counter(), Counter(), Counter(), {}
    distinct_from_pair = {"marked_source_distinct_nonzero_at_receiver": 0,
                          "marked_source_distinct_nonzero_inside_forming_component": 0,
                          "marked_source_distinct_nonzero_outside_forming_component": 0}
    covered_faces = Counter()
    for i, event in enumerate(events):
        mark = forming[i]
        cid = int(mark["component_id"])
        original_pairs = [(int(mark[side + "_face_id"]), int(mark[side + "_curl"])) for side in ("left", "right")]
        receiving = [(int(face), int(curl)) if seen else (None, None)
                     for face, curl, seen in zip(dest_ids[i], dest_curls[i], dest_seen[i], strict=True)]
        nfaces = int(dest_seen[i].sum())
        comparison = (classify(dict(original_pairs), receiving, component_faces[cid]) if nfaces == 3
                      else (None,) * 6 + ("coverage_partial",))
        a = int(src_perimeter[i]) if src_seen[i].all() else None
        b = int(dest_perimeter[i]) if nfaces == 3 else None
        star = compare_star(a, b)
        face_fields = [value for pair in original_pairs + receiving for value in pair]
        writer.writerow((board, cid, *(int(event[k]) for k in offsets),
                         *face_fields, nfaces, *comparison, a, b, star))
        results[comparison[-1]] += 1
        enclosing[star] += 1
        covered_faces[nfaces] += 1
        if nfaces == 3 and any(value for _, value in original_pairs):
            distinct_from_pair["marked_source_distinct_nonzero_at_receiver"] += int(comparison[1] > 0)
            distinct_from_pair["marked_source_distinct_nonzero_inside_forming_component"] += int(comparison[4] > 0)
            distinct_from_pair["marked_source_distinct_nonzero_outside_forming_component"] += int(comparison[5] > 0)
        if event["active_axis"] == "Z" and event["corrected_active"] == "0":
            weak_lower[comparison[-1]] += 1
        if comparison[-1] == "receiver_quiet" and event["active_axis"] == "Z" and event["corrected_active"] == "0":
            examples.setdefault("marked_source_quiet_receiver_lower_Z", {
                "component_id": cid, **{k: int(event[k]) for k in offsets},
                "source_forming_faces": original_pairs, "receiver_faces": receiving,
                "source_star_sum": a, "receiver_star_sum": b})
    require(len(events) == {"l13": 5544, "l202": 74020}[board], "Missing bookings")
    return {"bookings": len(events), "participating_footprints": len(footprint_ids),
            "archive_coverage": archive_coverage(board, graph, rows, core, len(events), len(seams)),
            "receiver_faces_covered": dict(sorted(covered_faces.items())),
            "forming_face_comparison": dict(sorted(results.items())),
            "distinct_from_forming_pair_audit": distinct_from_pair,
            "sender_Z_receiver_lower_by_comparison": dict(sorted(weak_lower.items())),
            "station_outer_boundary_comparison": dict(sorted(enclosing.items())), "examples": examples,
            "input_sha256": hashes}


def measure(cache13, cache202, dest):
    require(sha256_bytes(verified_blob("coupled_run.cpp")).hexdigest() == KERNEL_SHA, "Changed material kernel or terminal write set")
    with (dest / TABLE).open("wb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0, compresslevel=6) as binary:
            with io.TextIOWrapper(binary, encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(FIELDS)
                boards = {b: board_audit(b, cache, writer)
                          for b, cache in (("l13", cache13), ("l202", cache202))}
    return {"law": "Reciprocal Seam v3", "release": "20261201-versioned-v3",
            "audited_primary_material_kernel_sha256": KERNEL_SHA,
            "fixed_contour_terminal_update_theorem_sha256": sha256(HERE / "settled_contours.lean"),
            "measurement": "Three native faces in outgoing slot order per station. Their radial seams cancel. "
                           "The external perimeter is independently summed over arcs away from the tagged station. "
                           "Missing reporting ports censor a face. Curl is measured in signed strict-service increments.",
            "scope": "Every archived distinct third delivery from a complete marked component in the trimmed "
                     "Level 13 first shard or Level 202 radius-3000 core. The settled formation receipts precede "
                     "terminal acquisition. Matching contours on this cut give spatial compatibility only.",
            "topology_certified_deliveries": 0, "boards": boards, "table_sha256": sha256(dest / TABLE)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--level13-cache", type=Path, required=True)
    p.add_argument("--level202-cache", type=Path, required=True)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    with TemporaryDirectory(dir=HERE) as temp:
        dest = Path(temp)
        report = measure(args.level13_cache, args.level202_cache, dest)
        (dest / REPORT).write_text(json.dumps(report, indent=2) + "\n")
        for name in (TABLE, REPORT):
            if args.verify:
                require(sha256(dest / name) == sha256(HERE / name), "Changed " + name)
            else:
                (dest / name).replace(HERE / name)
    print("Verified native contours for 79,564 archived third deliveries.")


if __name__ == "__main__":
    main()
