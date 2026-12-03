"""Join receiver charge-code outcomes to five measured signed contours in the v3 core."""

import argparse
from collections import Counter, defaultdict
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
DEFAULT_RECEIPT = HERE.parents[2] / "reciprocal_seam/runs/level202-r3000/level202-central.json"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def contour(graph, reverse, rows, core, start, slot):
    """Read a face only if its entire walk is certified and its endpoint receipts agree."""
    directions = []
    owner, port = start, slot
    for _ in range(6):
        peer = int(graph[owner, port])
        if peer >= len(core) or not core[peer]:
            return None
        back = int(reverse[owner, port])
        check(graph[peer, back] == owner and reverse[peer, back] == port, "Nonreciprocal seam")
        a, b = int(rows[owner, 4+port]), int(rows[peer, 4+back])
        check(a >> 4 == b >> 4 and (a & 3) == (b >> 2 & 3) and (a >> 2 & 3) == (b & 3),
              "Inconsistent signed receipt")
        increment = 0
        if a >> 4 == 1:
            increment = ((a & 3) - (a >> 2 & 3)) // 2
            check(abs(increment) == 1, "Unexpected strict formation")
        directions.append((owner, peer, increment))
        owner, port = peer, (back + 1) % 3
        if (owner, port) == (start, slot):
            check(len(directions) in (5, 6), "Invalid face length")
            return directions
    raise ValueError("Face did not close")


def scan(material, receipt_file):
    receipt = json.loads(receipt_file.read_text())
    n = receipt["buffered_owners"]
    pins = {}

    def load(name, dtype, shape):
        path = material / name
        with path.open("rb") as stream:
            digest = file_digest(stream, "sha256").hexdigest()
        check(digest == receipt["inputs_sha256"][name], f"Input digest mismatch: {name}")
        pins[name] = digest
        return np.memmap(path, mode="r", dtype=dtype, shape=shape)

    graph = load("neighbors.u32", "<u4", (n, 3))
    reverse = load("reverse.u8", "u1", (n, 3))
    rows = load("rows.u8", "u1", (n, 48))
    core = load("core-mask.u8", "u1", (n,))
    keys = load("keys.u64", "<u8", (n,))
    counts, idle_joint, pulsed_joint = Counter(), Counter(), Counter()
    fingerprints = defaultdict(Counter)
    witnesses = {}

    for source in np.flatnonzero((core != 0) & (rows[:, 2] == 2) & (rows[:, 22] == 1)
                                 & ((rows[:, 34] & 3) == 2)):
        source = int(source)
        strict, route = int(rows[source, 3]), int(rows[source, 23])
        partner, receiver = int(graph[source, strict]), int(graph[source, route])
        if partner == receiver or partner >= n or receiver >= n or not core[partner] or not core[receiver]:
            continue
        back = int(reverse[source, route])
        raw, corr = (int(rows[source, k]) for k in (35, 36))
        check(graph[receiver, back] == source and
              rows[receiver, 37+back] == 16 + 2*(raw & 1) + (corr & 1),
              "Receiving record differs from the source")
        check(rows[partner, 45] == rows[source, 34] >> 2 and
              rows[partner, 46] == (raw >> 1) + (corr & 2), "Original partner copy differs")
        active, passive = (corr & 1) - 1, (corr >> 1) - 1
        # The passive bit acquires a Q-code label only on its own Z-axis trial.
        zz = rows[source, 34] == 10
        idle = zz and rows[source, 29] == 0
        if idle:
            idle_joint[f"{active},{passive}"] += 1
        if zz and 1 <= rows[source, 29] <= 24:
            pulsed_joint[f"{active},{passive}"] += 1
        counts["active_z_distinct_third_all_stations_in_core"] += 1
        sites = [(source, strict), (partner, int(reverse[source, strict]))]
        sites.extend((receiver, k) for k in range(3))
        faces = [contour(graph, reverse, rows, core, o, s) for o, s in sites]
        if any(f is None for f in faces):
            counts["excluded_incomplete_contours"] += 1
            continue
        sums = tuple(sum(e[2] for e in face) for face in faces)
        counts["all_five_contours_inside"] += 1
        if active == -1 and any(sums[:2]) and not any(sums[2:]):
            counts["lower_with_forming_mark_and_no_receiving_mark"] += 1
        if active == -1 and not any(sums[2:]):
            counts["lower_with_three_zero_receiving_curls"] += 1
        if not idle:
            continue
        fingerprints[sums][active] += 1
        # On the isolated dipole the entire two-face exterior is directly read as quiet.
        exterior = faces[0][1:] + faces[1][1:]
        check(faces[0][0][:2] == (source, partner) and faces[1][0][:2] == (partner, source),
              "Wrong starting seam")
        if all(increment == 0 for _, _, increment in exterior):
            counts["idle_zz_isolated_dipoles_with_exact_zero_exterior"] += 1
            check(sorted(sums[:2]) == [-1, 1], "Unexpected isolated dipole")
            key = f"isolated_active_{active}"
            if key not in witnesses:
                base = int(receipt["key_offset_base"])
                witnesses[key] = {
                    "source_partner_receiver": [str(base+int(keys[o])) for o in (source, partner, receiver)],
                    "signed_source_face_sums_then_receiver_face_sums": sums,
                    "exterior_directed_edges": len(exterior), "exterior_circulation": 0,
                    "receiver_code_charge": active, "original_partner_code_charge": passive}
    mixed = {s:c for s,c in fingerprints.items() if len(c) == 2}
    return {
        "release": receipt["release"], "level": receipt["level"], "seed": receipt["base_seed"],
        "reporting_observers": receipt["reporting_owners"], "input_hashes": pins,
        "counts": dict(counts), "code_assignments": {"lower_z": -1, "upper_z": 0},
        "idle_zz_receiver_partner_code_charges": dict(sorted(idle_joint.items())),
        "one_port_pulse_zz_receiver_partner_code_charges": dict(sorted(pulsed_joint.items())),
        "idle_zz_complete_five_face_comparisons": sum(sum(c.values()) for c in fingerprints.values()),
        "idle_zz_five_face_signatures_returning_both_code_charges": len(mixed),
        "idle_zz_records_on_those_ambiguous_signatures": sum(sum(c.values()) for c in mixed.values()),
        "idle_zz_signed_face_histogram": [
            {"signed_sums": list(s), "lower_charge_reads": c[-1], "upper_charge_reads": c[0]}
            for s,c in sorted(fingerprints.items())],
        "isolated_dipole_examples": witnesses,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--receipt", type=Path, default=DEFAULT_RECEIPT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(scan(args.material, args.receipt)))
    if args.verify:
        check(result == json.loads((HERE / "results.json").read_text()), "Results differ")
    else:
        print(json.dumps(result, indent=2))
