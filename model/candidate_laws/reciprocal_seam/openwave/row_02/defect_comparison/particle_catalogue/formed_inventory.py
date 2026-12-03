"""Account by native station for every observed formed weak half in the two reporting cores.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from contextlib import ExitStack, contextmanager
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..catalogue import catalogue_inputs, seam_columns, sha256
from ..formation_work import require
from ..inverse_catalogue import material
from .transport_topology import HERE, reporting_mask, read_stars, compare_star, classify

SEAMS = "seam-dispositions.csv.gz"
UNLINKED = "unlinked-formed-halves.csv.gz"
REPORT = "formed-inventory.json"
SUPPLEMENTAL_CONTOURS = "supplemental-third-contours.csv.gz"
SEAM_FIELDS = ("board", "component_id", "source_offset", "partner_offset", "source_terminal_status",
               "partner_terminal_status", "disposition", "receiver_offset", "receiver_slot", "incoming_byte")
UNLINKED_FIELDS = ("board", "station_offset", "partner_offset", "station_role", "partner_in_core",
                   "terminal_status", "disposition", "receiver_offset", "receiver_slot", "incoming_byte")
CONTOUR_FIELDS = ("board", "source_offset", "partner_offset", "receiver_offset", "source_left_face",
                  "source_left_curl", "source_right_face", "source_right_curl", "receiver_face_0",
                  "receiver_curl_0", "receiver_face_1", "receiver_curl_1", "receiver_face_2",
                  "receiver_curl_2", "forming_faces_covered", "covered_faces", "outcome",
                  "source_star_sum", "receiver_star_sum", "star_comparison")


@contextmanager
def csv_writer(path, columns):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=6) as packed:
            with io.TextIOWrapper(packed, encoding="utf8", newline="") as out:
                writer = csv.writer(out, lineterminator="\n")
                writer.writerow(columns)
                yield writer


def dispositions(stations, graph, rows, keys, core):
    """Describe each station's own terminal operation; retain blanks for withheld bookings."""
    partner = graph[stations, rows[stations, 3]]
    require(partner < len(rows), "Unavailable reciprocal formation peer")
    on_left = keys[stations] < keys[partner]
    status = rows[stations, 22]
    require((status >= 1) & (status <= 8), "Unrecognized terminal status")
    require((rows[stations, 2] == 2) & (rows[partner, 2] == 2) &
            (graph[partner, rows[partner, 3]] == stations), "Uncorroborated original formation")
    labels = np.where(on_left, "unacquired", "passive_partner").astype(object)
    booked = np.flatnonzero(status == 1)
    source, held = stations[booked], partner[booked]
    require(on_left[booked], "A passive partner issued a booking")
    active_receiver = graph[source, rows[source, 23]]
    require(active_receiver < len(rows), "Unavailable booked station")
    reverse = graph[active_receiver] == source[:, None]
    require(reverse.sum(axis=1) == 1, "Booked receiver has no reciprocal port")
    slot = reverse.argmax(axis=1)
    observable = (core[active_receiver] != 0) & (core[held] != 0)
    labels[booked] = np.where(observable, np.where(active_receiver == held, "original_partner", "third_in_core"),
                              "exterior_participant")
    delivery_byte = 16 + 2 * (rows[source, 35] & 1) + (rows[source, 36] & 1)
    require(rows[active_receiver[observable], 37 + slot[observable]] == delivery_byte[observable],
            "Receiver rejects the raw or corrected formed-stock read")
    require((rows[held[observable], 45] == rows[source[observable], 34] // 4) &
            (rows[held[observable], 46] ==
             (rows[source[observable], 35] // 2) + 2 * (rows[source[observable], 36] // 2)),
            "Held partner rejects the booked read")
    receiver_key = np.full(len(stations), -1, dtype=np.int64)
    receiver_slot = np.full(len(stations), -1, dtype=np.int8)
    inbox = np.full(len(stations), -1, dtype=np.int16)
    receiver_key[booked] = keys[active_receiver]
    receiver_slot[booked] = slot
    inbox[booked[observable]] = delivery_byte[observable]
    return partner, on_left, labels, receiver_key, receiver_slot, inbox


def nullable(value):
    return None if value < 0 else int(value)


def supplemental_contours(board, source, held, graph, rows, keys, core, writer):
    receiver = graph[source, rows[source, 23]]
    src_face, src_curl, src_seen, src_star = read_stars(source, graph, rows, keys, core)
    dst_face, dst_curl, dst_seen, dst_star = read_stars(receiver, graph, rows, keys, core)
    outcomes = Counter()
    for i, owner in enumerate(source):
        left = int(rows[owner, 3])
        source_faces = [(int(src_face[i, j]), int(src_curl[i, j])) if src_seen[i, j] else (None, None)
                        for j in (left, (left + 1) % 3)]
        receiving = [(int(dst_face[i, j]), int(dst_curl[i, j])) if dst_seen[i, j] else (None, None)
                     for j in range(3)]
        forming_seen = sum(face is not None for face, _ in source_faces)
        receiving_seen = int(dst_seen[i].sum())
        # Membership in an entire source component is censored. This outcome
        # compares signed measurements only by physical face identity.
        outcome = (classify(dict(source_faces), receiving, set())[-1]
                   if forming_seen == 2 and receiving_seen == 3 else "coverage_partial")
        a = int(src_star[i]) if src_seen[i].all() else None
        b = int(dst_star[i]) if receiving_seen == 3 else None
        writer.writerow((board, int(keys[owner]), int(keys[held[i]]), int(keys[receiver[i]]),
                         *(v for pair in source_faces + receiving for v in pair), forming_seen,
                         receiving_seen, outcome, a, b, compare_star(a, b)))
        outcomes[outcome] += 1
    return dict(sorted(outcomes.items()))


def inventory(board, cache, seam_writer, unlinked_writer, contour_writer):
    _, seam_path, hashes = catalogue_inputs(cache, board)
    marks = seam_columns(seam_path)
    graph, rows, keys = material(cache, board, hashes)
    core = reporting_mask(board, cache, graph, hashes)
    source, partner = [np.searchsorted(keys, marks[k]) for k in ("first_offset", "second_offset")]
    require((source < len(keys)).all() and (partner < len(keys)).all() and
            (keys[source] == marks["first_offset"]).all() and (keys[partner] == marks["second_offset"]).all(),
            "Published marked seam has unknown address")
    endpoints = np.concatenate((source, partner))
    require((core[endpoints] != 0) & (rows[endpoints, 2] == 2), "Complete component lacks a reporting formed half")
    require(len(np.unique(endpoints)) == len(endpoints), "One formed station assigned to multiple strict writes")
    all_halves = np.flatnonzero((core != 0) & (rows[:, 2] == 2))
    outside = np.setdiff1d(all_halves, endpoints)
    require(np.array_equal(np.sort(np.r_[outside, endpoints]), all_halves), "Formed stations missing or duplicated")

    held, left, labels, receiver, slot, inbox = dispositions(source, graph, rows, keys, core)
    require(left & (held == partner), "Marked source disagrees with its held partner")
    for i in range(len(source)):
        seam_writer.writerow((board, int(marks["component_id"][i]), int(keys[source[i]]),
                              int(keys[partner[i]]), int(rows[source[i], 22]), int(rows[partner[i], 22]),
                              labels[i], nullable(receiver[i]), nullable(slot[i]), nullable(inbox[i])))
    linked_counts = Counter(labels)

    ext_partners, ext_left, ext_labels, ext_receivers, ext_slots, ext_inbox = dispositions(outside, graph, rows, keys, core)
    for i, owner in enumerate(outside):
        peer = ext_partners[i]
        unlinked_writer.writerow((board, int(keys[owner]), int(keys[peer]),
                                  "lower_source" if ext_left[i] else "held_partner", int(core[peer] != 0),
                                  int(rows[owner, 22]), ext_labels[i], nullable(ext_receivers[i]),
                                  nullable(ext_slots[i]), nullable(ext_inbox[i])))
    other_counts = Counter(ext_labels)
    third = ext_labels == "third_in_core"
    supplemental = supplemental_contours(board, outside[third], ext_partners[third],
                                         graph, rows, keys, core, contour_writer)
    coverage = json.loads((HERE / "transport-topology.json").read_text())["boards"][board]
    require(len(all_halves) == coverage["archive_coverage"]["formed_weak_half_station_records"] and
            linked_counts["third_in_core"] == coverage["bookings"] and
            other_counts["third_in_core"] == coverage["archive_coverage"]["distinct_third_excluded_incomplete_footprint"],
            "Formed-half inventory differs from the archived third-receiver cohort")
    for label, key in (("original_partner", "formed_booked_back_to_original_partner_all_in_core"),
                       ("exterior_participant", "formed_acquisitions_one_or_more_participants_outside_core")):
        require(linked_counts[label] + other_counts[label] == coverage["archive_coverage"][key],
                "Booked-station totals differ: " + label)
    return {"reporting_formed_stations": len(all_halves), "distinct_named_stations_on_complete_seams": len(endpoints),
            "reporting_formed_stations_outside_complete_footprints": len(outside),
            "complete_seam_dispositions": dict(sorted(linked_counts.items())),
            "supplemental_station_dispositions": dict(sorted(other_counts.items())),
            "supplemental_third_forming_face_comparison": supplemental,
            "supplemental_stations_with_exterior_partner": int(np.count_nonzero(core[ext_partners] == 0)),
            "input_sha256": hashes}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--level13-cache", type=Path, required=True)
    p.add_argument("--level202-cache", type=Path, required=True)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    with TemporaryDirectory(dir=HERE) as temporary:
        dest = Path(temporary)
        with ExitStack() as stack:
            seam = stack.enter_context(csv_writer(dest / SEAMS, SEAM_FIELDS))
            side = stack.enter_context(csv_writer(dest / UNLINKED, UNLINKED_FIELDS))
            contours = stack.enter_context(csv_writer(dest / SUPPLEMENTAL_CONTOURS, CONTOUR_FIELDS))
            boards = {board: inventory(board, cache, seam, side, contours)
                      for board, cache in (("l13", args.level13_cache), ("l202", args.level202_cache))}
        report = {"law": "Reciprocal Seam v3", "release": "20261201-versioned-v3",
                  "scope": "Every reporting owner whose registered payload is a repair-formed weak half. "
                           "A complete seam supplies two distinct station identities. Supplemental rows "
                           "name every remaining reporting owner individually with its reciprocal partner.",
                  "terminal_status_definition": "coupled/row_schema.json column 22",
                  "tables_sha256": {f: sha256(dest / f) for f in (SEAMS, UNLINKED, SUPPLEMENTAL_CONTOURS)},
                  "boards": boards}
        (dest / REPORT).write_text(json.dumps(report, indent=2) + "\n")
        for name in (SEAMS, UNLINKED, SUPPLEMENTAL_CONTOURS, REPORT):
            if args.verify:
                require(sha256(dest / name) == sha256(HERE / name), "Changed formed inventory: " + name)
            else:
                (dest / name).replace(HERE / name)
    print("Accounted for every repair-formed station in both reporting cores.")


if __name__ == "__main__":
    main()
