"""Check the existing 3+1 witness and the first difference between two event orders."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from struct import iter_unpack

from ...cosmology.causal import RecordReader, reflexive_ancestry, replay_cone

HERE = Path(__file__).resolve().parent
PLACEMENT = HERE / "order-geometry.json"
RESULT = HERE / "causal-reading.json"
STOP = 6


def check_first_receipts(reader, arrivals):
    prefix = f"api/{reader.name}/"
    info = json.loads(reader.checked(prefix + "versions.json").read_bytes())
    entry = prefix + "version-entries.bin"
    offsets = info["offsets"]
    size = info["entry_bytes"]
    receipt = reader.manifest["files"][entry]
    path = reader.archive / entry
    if (info["observer"] != reader.receipt["observer_native_address"]
            or info["entries_sha256"] != receipt["sha256"] or size != 9
            or path.stat().st_size != receipt["bytes"]):
        raise ValueError("First-receipt index does not match the registered archive")
    with path.open("rb") as file:
        raw = file.read(size * offsets[STOP + 1])
    registered = {}
    for version in range(STOP + 1):
        words = raw[size * offsets[version]:size * offsets[version + 1]]
        for address, kind in iter_unpack("<QB", words):
            registered[address] = (version, *divmod(kind, 4))
    if registered != arrivals or len(registered) != offsets[STOP + 1]:
        raise ValueError("Replayed first receipts differ from the archived prefix")
    return sha256(raw).hexdigest()


def measure(reader, placement):
    events, parents, index, arrivals = replay_cone(reader, STOP)
    named = [(reader.key(owner), version) for owner, version in events]
    ancestry = reflexive_ancestry(parents)
    start = index[reader.centre, 0]
    ball = cache(reader.ball)
    window = []
    first_disagreement = None
    chart_check = None
    for span in range(1, STOP + 1):
        tip = index[reader.centre, span]
        productive = {
            i for i in range(tip + 1)
            if (ancestry[tip] >> i) & (ancestry[i] >> start) & 1
        }
        consultations = {
            i for i, (owner, version) in enumerate(events)
            if version <= span and owner in ball(reader.centre, min(version, span - version))
        }
        if not productive <= consultations:
            raise ValueError("A productive dependency lies outside the consultation cone")
        extra_pairs = []
        for i, j in combinations(sorted(productive), 2):
            a, t = events[i]
            b, u = events[j]
            if t < u and b in ball(a, u - t) and not (ancestry[j] >> i) & 1:
                extra_pairs.append((u - t, i, j))
        pairs = sum((ancestry[i] >> j) & 1 for j, i in combinations(sorted(productive), 2))
        window.append({
            "tip_version": span,
            "productive_events": len(productive),
            "consultation_events": len(consultations),
            "productive_pairs": pairs,
            "extra_consultation_pairs_on_shared_events": len(extra_pairs),
        })
        if extra_pairs and first_disagreement is None:
            steps, earlier, later = min(extra_pairs)
            a, t = events[earlier]
            b, _ = events[later]
            if steps != 1:
                raise ValueError("Expected a direct comparison on the first differing window")
            slot, = (s for s, peer in reader.neighbors(b).items() if peer == a)
            back, = (s for s, peer in reader.neighbors(a).items() if peer == b)
            sender_origins = set(ball(a, t))
            receiver_origins = set(ball(b, t))
            later_origins = sender_origins - receiver_origins
            for s, peer in reader.neighbors(b).items():
                if s < slot:
                    later_origins.difference_update(ball(peer, t))
            if later_origins:
                raise ValueError("The omitted sender supplies a new origin on this turn")
            native = reader.rows["rows.u8"]
            first_disagreement = {
                "tip_version": span,
                "earlier_record": named[earlier],
                "later_record": named[later],
                "sender_and_receiver_slots": [back, slot],
                "local_service_rank": int.from_bytes(
                    native[b, 8 + 2 * slot:10 + 2 * slot], "little"
                ),
                "sender_and_receiver_terminal_status": [int(native[a, 22]), int(native[b, 22])],
                "later_productive_parents": [named[k] for k in parents[later]],
                "sender_origins": len(sender_origins),
                "sender_origins_already_known_at_receiver": len(sender_origins & receiver_origins),
                "sender_origins_credited_to_earlier_slots": len(sender_origins - receiver_origins),
            }
        if span == 4:
            chart_check = compare_placement(placement, productive, consultations, named, ancestry)
    if chart_check is None or first_disagreement is None:
        raise ValueError("Missing registered chart or first differing comparison")
    return {
        "centre_offset": reader.key(reader.centre),
        "replayed_central_first_receipts": len(arrivals),
        "first_receipt_prefix_sha256": check_first_receipts(reader, arrivals),
        "closed_windows": window,
        "nonplanar_chart": chart_check,
        "first_disagreement": first_disagreement,
    }


def compare_placement(placement, productive, consultations, named, ancestors):
    event_indices = {named[i]: i for i in productive}
    lift = placement["nonplanar_order_witness"]
    ordered = [tuple(event) for event in placement["events_in_coordinate_order"]]
    if set(ordered) != set(event_indices) or consultations != productive:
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
        ia, ib = event_indices[a], event_indices[b]
        if (norm == 0 or (norm > 0 and dt > 0) != bool(ancestors[ib] >> ia & 1)
                or (norm > 0 and dt < 0) != bool(ancestors[ia] >> ib & 1)):
            raise ValueError(f"The chart misclassifies {a} and {b}")
        timelike += norm > 0
    total = len(ordered) * (len(ordered) - 1) // 2
    return {"pairs": total, "timelike_pairs": timelike, "spacelike_pairs": total - timelike}


def run(archive):
    raw = PLACEMENT.read_bytes()
    placement = json.loads(raw)
    readers = [RecordReader(archive, radius) for radius in (3000, 7904)]
    small, large = [measure(reader, placement) for reader in readers]
    if small != large:
        raise ValueError("The two registered cuts disagree on the causal reading")
    return {
        "release": readers[0].manifest["release"],
        "manifest_sha256": {reader.name: reader.manifest_digest for reader in readers},
        "placement_sha256": sha256(raw).hexdigest(),
        **large,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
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
