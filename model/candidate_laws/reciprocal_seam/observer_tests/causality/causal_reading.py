"""Check the existing 3+1 witness and the first difference between two event orders."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from tools.strict_json import load
from ...openwave.row_21.signal_order import chart, journal

HERE = Path(__file__).resolve().parent
PLACEMENT = HERE / "order-geometry.json"
RESULT = HERE / "causal-reading.json"
STOP = 6


def measure(record, placement):
    graph, loads, depths = journal.window(record)
    catalogues, ingress = journal.replay(graph, loads, depths)
    distances = journal.check_native(graph, loads, depths, catalogues, ingress)
    direct, ancestry = journal.productive_ancestors(graph, ingress)
    centre = chart.CENTRE
    rows = chart.load_chart(record)
    arrivals = {o: (v, s, loads[o]) for v in range(STOP+1) for o, s in ingress[centre, v].items()}
    if arrivals != chart.first_receipts(record):
        raise ValueError("Replayed first receipts differ from the archived prefix")
    window = []
    first_disagreement = None
    chart_check = None
    for span in range(1, STOP + 1):
        productive = {event for event in ancestry[centre, span] if (centre, 0) in ancestry[event]}
        consultations = {
            (owner, version) for owner, version in ingress if depths[owner] <= min(version, span-version)
        }
        if not productive <= consultations:
            raise ValueError("A productive dependency lies outside the consultation cone")
        extra_pairs = []
        ordered = sorted(productive, key=lambda event: (event[1], event[0]))
        for earlier, later in combinations(ordered, 2):
            a, t = earlier
            b, u = later
            if t < u and distances[a][b] <= u-t and earlier not in ancestry[later]:
                extra_pairs.append((u-t, t, a, b))
        pairs = sum(len(ancestry[e] & productive)-1 for e in productive)
        window.append({
            "tip_version": span,
            "productive_events": len(productive),
            "consultation_events": len(consultations),
            "productive_pairs": pairs,
            "extra_consultation_pairs_on_shared_events": len(extra_pairs),
        })
        if extra_pairs and first_disagreement is None:
            steps, t, a, b = min(extra_pairs)
            if steps != 1:
                raise ValueError("Expected a direct comparison on the first differing window")
            slot, = (s for s, peer in graph[b].items() if peer == a)
            back, = (s for s, peer in graph[a].items() if peer == b)
            sender_origins = set(catalogues[a, t])
            receiver_origins = set(catalogues[b, t])
            later_origins = sender_origins - receiver_origins
            for s, peer in graph[b].items():
                if s < slot:
                    later_origins.difference_update(catalogues[peer, t])
            if later_origins:
                raise ValueError("The omitted sender supplies a new origin on this turn")
            sender = bytes.fromhex(rows[a]["native_hex"])
            receiver = bytes.fromhex(rows[b]["native_hex"])
            first_disagreement = {
                "tip_version": span,
                "earlier_record": (a, t),
                "later_record": (b, t+1),
                "sender_and_receiver_slots": [back, slot],
                "local_service_rank": int.from_bytes(
                    receiver[8 + 2 * slot:10 + 2 * slot], "little"
                ),
                "sender_and_receiver_terminal_status": [sender[22], receiver[22]],
                "later_productive_parents": [(b, t)] + [(peer, t) for _, peer in sorted(graph[b].items())
                                                        if (peer, t) in direct[b, t+1]],
                "sender_origins": len(sender_origins),
                "sender_origins_already_known_at_receiver": len(sender_origins & receiver_origins),
                "sender_origins_credited_to_earlier_slots": len(sender_origins - receiver_origins),
            }
        if span == 4:
            chart_check = compare_placement(placement, productive, consultations, ancestry)
    if chart_check is None or first_disagreement is None:
        raise ValueError("Missing registered chart or first differing comparison")
    return {
        "centre_offset": centre,
        "replayed_central_first_receipts": len(arrivals),
        "first_receipt_prefix_sha256": sha256(bytes.fromhex(record["first_receipt_bytes_hex"])).hexdigest(),
        "closed_windows": window,
        "nonplanar_chart": chart_check,
        "first_disagreement": first_disagreement,
    }


def compare_placement(placement, productive, consultations, ancestors):
    lift = placement["nonplanar_order_witness"]
    ordered = [tuple(event) for event in placement["events_in_coordinate_order"]]
    if set(ordered) != productive or consultations != productive:
        raise ValueError("The registered version-four interval differs from the proposed chart")
    points = {}
    for event, (time, x, y) in zip(
        ordered, placement["flat_two_space_one_time_coordinates_t_x_y"], strict=True
    ):
        z = lift["chosen_z_chart_units"] if event[0] == lift["owner_given_nonzero_z"] else 0
        points[event] = time, x, y, z
    timelike = 0
    for a, b in combinations(ordered, 2):
        dt, dx, dy, dz = (y - x for x, y in zip(points[a], points[b], strict=True))
        norm = dt * dt - dx * dx - dy * dy - dz * dz
        if (norm == 0 or (norm > 0 and dt > 0) != (a in ancestors[b])
                or (norm > 0 and dt < 0) != (b in ancestors[a])):
            raise ValueError(f"The chart misclassifies {a} and {b}")
        timelike += norm > 0
    total = len(ordered) * (len(ordered) - 1) // 2
    return {"pairs": total, "timelike_pairs": timelike, "spacelike_pairs": total - timelike}


def run(archive=None):
    raw = PLACEMENT.read_bytes()
    placement = json.loads(raw)
    record = load(chart.OUT) if archive is None else chart.verify_archive(archive)
    return {
        "release": record["release"],
        "manifest_sha256": record["manifest_sha256"],
        "placement_sha256": sha256(raw).hexdigest(),
        **measure(record, placement),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, nargs="?", help="verify both mounted archive cuts before replay")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    # Round-trip tuples as the JSON observer record represents them.
    output = json.dumps(result, indent=2) + "\n"
    if args.verify:
        if output != RESULT.read_text():
            raise SystemExit("Replayed causal reading differs from the stored record")
        print("Verified the four-version chart and the first differing consultation on both cuts.")
    else:
        print(output, end="")
