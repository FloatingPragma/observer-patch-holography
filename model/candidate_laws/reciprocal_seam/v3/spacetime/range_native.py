"""Check which native readings refer to the landmark with the two fitted ranges."""

import argparse
from collections import Counter
import json
from math import isqrt
from pathlib import Path

from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from ..observer_tests.causality.order_geometry import analyze


HERE = Path(__file__).resolve().parent


def propagation_witness(events, coordinates, edges, home, target):
    """Allow a unit-speed transfer followed by a nonnegative recording delay."""
    remote_edges = 0
    local_edges = 0
    target_delays = []
    distances = {}
    for a, b in edges:
        owner, receiver = events[a][0], events[b][0]
        t1, *x1 = coordinates[a]
        t2, *x2 = coordinates[b]
        dt = t2 - t1
        squared_length = sum((u - v)**2 for u, v in zip(x1, x2, strict=True))
        require(dt == 100 and dt**2 > squared_length, "A productive edge exceeds its chart time budget")
        if owner == receiver:
            require(squared_length == 0, "Expected a stationary endpoint")
            local_edges += 1
            continue
        remote_edges += 1
        link = tuple(sorted((owner, receiver)))
        require(distances.setdefault(link, squared_length) == squared_length,
                "One link changes length across its observed transfers")
        if set(link) == {home, target}:
            length = isqrt(squared_length)
            require(length**2 == squared_length, "Unexpected fitted range")
            target_delays.append(dt - length)
    require(target_delays and len(set(target_delays)) == 1, "Unequal delay on the selected baseline")
    return {"remote_transfers": remote_edges, "distinct_transmitting_links": len(distances),
            "local_previous_versions": local_edges, "target_link_transfers": len(target_delays),
            "target_assigned_duration": 100, "target_flight_plus_wait": [100-target_delays[0], target_delays[0]],
            "largest_squared_flight_distance_on_any_transfer": max(distances.values())}


def measure(material):
    directory = RUNS / "level202-r3000"
    run = json.loads((directory / "level202-central.json").read_text())
    causal = HERE.parent / "observer_tests/causality"
    past = json.loads((causal / "observer-past.json").read_text())
    require(past["archive_sha256"] == run["journal_file_sha256"] and
            all(run["inputs_sha256"][k] == v for k, v in past["material_sha256"].items()),
            "The two placements must refer to this certified journal and material")
    fit = analyze(past)
    require(fit == json.loads((causal / "order-geometry.json").read_text()), "The fitted placements differ")
    witness = fit["nonplanar_order_witness"]
    target = witness["owner_given_nonzero_z"]
    home = past["center_offset"]
    events = fit["events_in_coordinate_order"]
    reads = central_reads(directory / run["journal"], run, max_version=4)
    row = level202_rows(material, run)
    enrolled = enrolled_graph(row)
    peers, local = row(home)
    target_peers, distant = row(target)
    slot, back = peers.index(target), target_peers.index(home)
    require(enrolled(home)[slot] == target and enrolled(target)[back] == home, "Missing reciprocal enrollment")
    first_version, first_slot, load = reads[target]
    require((first_version, first_slot, load) == (1, slot, int(distant[0])), "Unmatched origin reading")
    primary, reciprocal = int(local[4+slot]), int(distant[4+back])
    depth = int.from_bytes(local[8+2*slot:10+2*slot], "little")
    require(depth == int.from_bytes(distant[8+2*back:10+2*back], "little") and
            (primary & 3, (primary >> 2) & 3, primary >> 4) ==
            ((reciprocal >> 2) & 3, reciprocal & 3, reciprocal >> 4), "Inconsistent primary seam reading")
    require(all(int(v) == 255 for v in local[24:47]), "The central terminal record contains a measurement")
    require(distant[22] == 1 and distant[2] == 1, "Expected an acquired held-code appointment")
    appointment_owner = target_peers[int(distant[23])]
    require(appointment_owner != home, "Booked detector on the tested baseline requires an additional test")
    receiver_peers, received = row(appointment_owner)
    copy = int(received[37 + receiver_peers.index(target)])
    require(copy == 8 + 2 * int(distant[31]) + int(distant[32]), "Unmatched material comparison")
    through = Counter(version for version, ingress, _ in reads.values() if ingress == slot)

    planar = fit["flat_two_space_one_time_coordinates_t_x_y"]
    raised = [p + [witness["chosen_z_chart_units"] if owner == target else 0]
              for p, (owner, _) in zip(planar, events, strict=True)]
    covers = past["display"]["covers"]
    alternatives = {label: propagation_witness(events, coords, covers, home, target)
                    for label, coords in (("planar", planar), ("raised", raised))}
    return {
        "scope": "Central native first receipts through version four, primary and terminal records at the "
                 "named endpoints, and all direct dependencies in their registered 19-event interval.",
        "observer_offset": home, "landmark_offset": target,
        "native_slots_center_and_landmark": [slot, back],
        "landmark_first_read_at_center_version_slot_load": list(reads[target]),
        "all_origin_reads_at_center_through_version_four": len(reads),
        "new_origins_supplied_through_landmark_slot_versions_one_to_four": [through[v] for v in range(1,5)],
        "primary_loads_center_landmark_decision_book_depth": [primary & 3, (primary >> 2) & 3, primary >> 4, depth],
        "center_terminal_status": int(local[22]), "center_hand_clicks_or_material_readings_present": False,
        "landmark_booked_receiver_offset": appointment_owner,
        "landmark_hand_bits_raw_and_corrected_exposures": [int(distant[33]),
            int.from_bytes(distant[40:42], "little"), int.from_bytes(distant[42:44], "little")],
        "booked_receiver_verified_copy": copy,
        "causal_transfer_witnesses": alternatives,
        "interpretation": "The source and receiver on the landmark's only clocked terminal appointment "
                          "are the landmark and a third station. The central journal records the ingress, "
                          "load and version, including multiple new reports via the same landmark. In the fitted "
                          "stationary charts, unit-speed flight followed by waiting until the recorded commit "
                          "accounts for every direct transfer with one fixed nonnegative wait per link in each "
                          "placement. These waits and the 100 chart units per version are witness parameters. "
                          "No native endpoint read splits propagation from waiting on this baseline. "
                          "The calculation concerns this menu and these two placements.",
        "journal_sha256": run["journal_file_sha256"], "material_sha256": past["material_sha256"],
        "order_uncompressed_sha256": fit["source_order_uncompressed_sha256"],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure(args.material)
    if args.verify:
        require(result == json.loads((HERE / "range-native.json").read_text()), "Range audit differs")
    else:
        print(json.dumps(result, indent=2))
