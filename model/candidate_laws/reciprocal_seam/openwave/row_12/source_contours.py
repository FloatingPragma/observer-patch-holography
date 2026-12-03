"""Read sharp contours and held-stock comparisons at the same Level 202 fixture."""

import argparse
from hashlib import sha256
import json
from math import sin
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_history.openwave.row_01.charge_contours import contour

from ...particles.standard_model import quark_channels
from ..row_09.witnessed_pair import read_inputs, require


HERE = Path(__file__).resolve().parent
RECEIPT = HERE.parents[1] / "runs/level202-r3000/level202-central.json"
OUTPUT = HERE / "source-contours.json"
GRAPH_AUDIT = HERE.parent / "row_02/defect_comparison/candidate_identifiability/graph-rims.json"


def face_edges(face):
    return zip(face, face[1:] + face[:1], strict=True)


def perimeter(faces):
    directed_edges = [edge for face in faces for edge in face_edges(face)]
    distinct_edges = set(directed_edges)
    require(len(directed_edges) == len(distinct_edges), "Inconsistent face orientations")
    rim = {(start, end) for start, end in distinct_edges if (end, start) not in distinct_edges}
    successor = dict(rim)
    require(len(successor) == len(rim) == len(set(successor.values())), "Branched rim")
    start = min(successor)
    station = start
    for step in range(1, len(rim) + 1):
        station = successor[station]
        require((station == start) == (step == len(rim)), "Rim must form one closed loop")
    return rim


def start_at_smallest(face):
    first = face.index(min(face))
    return face[first:] + face[:first]


def canonical_cycle(face):
    forward = start_at_smallest(face)
    backward = forward[:1] + forward[:0:-1]
    return min(forward, backward)


def archived_booking(arrays, birth):
    keys = arrays["keys.u64"]
    rows = arrays["rows.u8"]
    graph = arrays["neighbors.u32"]
    reverse = arrays["reverse.u8"]
    core = arrays["core-mask.u8"]
    offsets = [birth[field] for field in ("source_offset", "partner_offset", "receiver_offset")]
    source, partner, receiver = indices = [int(np.searchsorted(keys, offset)) for offset in offsets]
    require(all(index < len(keys) for index in indices), "Station outside archive")
    require([int(keys[index]) for index in indices] == offsets, "Wrong fixture")
    require(all(core[index] for index in indices), "Uncertified fixture")

    row = rows[source]
    require(row[2] == 2 and graph[source, row[3]] == partner, "Wrong original strict partner")
    outgoing_slot = row[23]
    return_slot = reverse[source, outgoing_slot]
    require(
        row[22] == 1
        and graph[source, outgoing_slot] == receiver
        and graph[receiver, return_slot] == source,
        "Wrong original receiver",
    )
    receiver_byte = int(rows[receiver, 37 + return_slot])
    raw_bit = int(row[35] & 1)
    corrected_bit = int(row[36] & 1)
    require(
        row[34] % 4 == 2 and receiver_byte == 16 + 2 * raw_bit + corrected_bit,
        "Wrong copied weak-Z result",
    )
    return source, partner, receiver_byte, corrected_bit - 1


def read_contours(arrays, source, partner):
    keys = arrays["keys.u64"]
    rows = arrays["rows.u8"]
    graph = arrays["neighbors.u32"]
    reverse = arrays["reverse.u8"]
    core = arrays["core-mask.u8"]
    edge_receipts = {}

    def read_face(owner, slot):
        walk = contour(graph, reverse, rows, core, owner, slot)
        require(walk is not None, "Uncertified face")
        for start, end, increment in walk:
            lower, higher = sorted((start, end))
            (lower_port,) = np.flatnonzero(graph[lower] == higher)
            higher_port = reverse[lower, lower_port]
            receipt = [
                int(rows[lower, 4 + lower_port]),
                int(rows[higher, 4 + higher_port]),
                int(increment if start == lower else -increment),
            ]
            previous = edge_receipts.setdefault((lower, higher), receipt)
            require(previous == receipt, "Inconsistent edge copy")
        return tuple(start for start, _, _ in walk)

    def signed_sum(edges):
        total = 0
        for start, end in edges:
            lower, higher = sorted((start, end))
            increment = edge_receipts[lower, higher][2]
            total += increment if start == lower else -increment
        return total

    def region(faces):
        rim = perimeter(faces)
        boundary = {start for start, _ in rim}
        interior = set().union(*faces) - boundary
        require(source in interior, "Source is not interior")
        if partner in boundary:
            partner_location = "boundary"
        elif partner in interior:
            partner_location = "interior"
        else:
            partner_location = "exterior"
        return {
            "perimeter_edges": len(rim),
            "signed_sum": signed_sum(rim),
            "archive_weak_partner": partner_location,
        }

    source_faces = [read_face(source, slot) for slot in range(3)]
    star = region(source_faces)
    source_face_records = [
        {
            "station_offsets": [int(keys[index]) for index in face],
            "signed_sum": signed_sum(face_edges(face)),
        }
        for face in source_faces
    ]
    require(
        sum(face["signed_sum"] for face in source_face_records) == star["signed_sum"],
        "Interior face sums disagree with the directly read perimeter",
    )

    adjacent_faces = {}
    for start, end in perimeter(source_faces):
        (return_slot,) = np.flatnonzero(graph[end] == start)
        neighbour = read_face(end, return_slot)
        adjacent_faces[canonical_cycle(neighbour)] = start_at_smallest(neighbour)
    # The same adjacent face may be reached along more than one boundary edge.
    enlargements = [
        {
            "added_face_offsets": [int(keys[index]) for index in face],
            **region([*source_faces, face]),
        }
        for _, face in sorted(adjacent_faces.items())
    ]
    records = [
        [int(keys[lower]), int(keys[higher]), *receipt]
        for (lower, higher), receipt in sorted(edge_receipts.items())
    ]
    return source_face_records, star, enlargements, records


def verify_independent_polygons(birth, star, enlargements):
    # The independent program discovers faces by enumerating chordless polygons.
    # Rebuild its ledger in the orientation used for each added polygon.
    ledger = []
    for entry in enlargements:
        face = entry["added_face_offsets"]
        canonical = canonical_cycle(face)
        oriented = canonical if canonical == face else canonical[::-1]
        ledger.append([oriented, entry["signed_sum"], entry["signed_sum"] - star["signed_sum"]])
    digest = sha256(json.dumps(ledger, separators=(",", ":")).encode()).hexdigest()
    (independent,) = [
        booking["source"]
        for booking in json.loads(GRAPH_AUDIT.read_bytes())["bookings"]
        if booking["board"] == "l202" and booking["footprint"] == birth["component_id"]
    ]
    require(
        independent["station"] == birth["source_offset"]
        and independent["winding"] == star["signed_sum"]
        and independent["oriented_extension_records_sha256"] == digest,
        "Independent polygon reconstruction disagrees",
    )
    return digest


def held_stock_readings(fixture, starts):
    by_labels = {tuple(filling["occupied_labels"]): filling for filling in fixture["fillings"]}
    _, charge_weights, _, _ = quark_channels.sheet()
    reported = (
        "occupied_labels",
        "measured_charge",
        "charge_simultaneous_99_radius",
        "independent_colour_centre_XY",
        "colour_pair_antisymmetric_clicks",
        "measured_C2_from_swaps",
    )
    readings = []
    # The colour pair and weak pair use the same two-site filling protocol.
    # Adding a lower weak stock keeps the two-colour representation fixed.
    for labels in ((), (3,), (4,), (0,), (0, 1), (3, 4), (0, 1, 4)):
        recorded = by_labels[labels]
        clicks = np.array(recorded["signed_pointer_plus_by_port"])
        charge = (
            len(labels) * (charge_weights @ (2 * clicks / starts - 1)) / sin(quark_channels.ANGLE)
        )
        centre = 2 * np.array(recorded["colour_centre_plus_XY"]) / starts - 1
        require(
            abs(charge - recorded["measured_charge"]) <= 0.5e-9
            and np.max(abs(centre - recorded["independent_colour_centre_XY"])) <= 0.5e-9,
            "Charge or centre differs from the registered detector counts",
        )
        readings.append({field: recorded[field] for field in reported})
    return readings


def measure(folder):
    arrays, hashes = read_inputs(folder, json.loads(RECEIPT.read_bytes()))
    channel_bytes = quark_channels.OUT.read_bytes()
    channels = json.loads(channel_bytes)
    (fixture,) = [fixture for fixture in channels["fixtures"] if fixture["board"] == "l202"]
    birth = fixture["birth"]
    source, partner, receiver_byte, weak_charge = archived_booking(arrays, birth)
    face_records, star, enlargements, edges = read_contours(arrays, source, partner)
    ledger_digest = verify_independent_polygons(birth, star, enlargements)
    starts = channels["shots_per_setting"]
    return {
        "law": "Reciprocal Seam v3",
        "footprint_and_archived_booking": birth,
        "archived_receiver_byte": receiver_byte,
        "archived_weak_Z_charge_code": weak_charge,
        "native_material_sha256": hashes,
        "held_stock_record_sha256": sha256(channel_bytes).hexdigest(),
        "source_faces": face_records,
        "source_star": star,
        "one_face_enlargements": enlargements,
        "independent_graph_ledger_sha256": ledger_digest,
        "edge_columns": [
            "lower_offset",
            "higher_offset",
            "lower_endpoint_byte",
            "higher_endpoint_byte",
            "signed_increment_lower_to_higher",
        ],
        "edge_receipts": edges,
        "held_replica_shots_per_setting": starts,
        "held_replica_interior_ports": fixture["available_interior_ports"],
        "held_replica_readings": held_stock_readings(fixture, starts),
        "scope": "The archived sharp rims and weak-Z receipt precede the separately prepared port fillings. "
        "The Ramsey and swap records contain no spatial contour of those fillings.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level202_material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.level202_material)
    if args.verify:
        require(result == json.loads(OUTPUT.read_bytes()), "Source-contour record changed")
        print(
            "Verified the source star, its nine enlargements and seven held-stock readings on the common fixture."
        )
    else:
        print(json.dumps(result, indent=2))
