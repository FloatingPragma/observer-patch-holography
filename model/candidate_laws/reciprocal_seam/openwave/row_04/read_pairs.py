"""Replay registered primary comparisons; test the specificity of a two-load read."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "v3" / "runs"


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def scan(run, runs):
    level, seed = run["level"], run["seed"]
    path = runs / f"level{level}-seed{seed}.npz"
    with np.load(path, allow_pickle=False) as archive:
        graph = archive["neighbors"]
        reverse = archive["reverse"]
        rows = archive["primary_rows"]
        check((int(archive["seed"]), int(archive["level"])) == (seed, level), "Wrong preparation")
    pins = run["native_provenance"]["geometry_sha256"]
    for array, digest in ((graph, pins["neighbors.u32"]), (reverse, pins["reverse.u8"]),
                          (rows, run["primary_rows_sha256"])):
        check(sha256(array.tobytes()).hexdigest() == digest, "Archive digest mismatch")

    n = len(rows)
    depths = rows[:, 8:14].copy().view("<u2")
    services = []
    for home, peers in enumerate(graph):
        for slot, peer in enumerate(map(int, peers)):
            if home >= peer:
                continue
            back = int(reverse[home, slot])
            check(graph[peer, back] == home, "Nonreciprocal address")
            left, right = int(rows[home, 4 + slot]), int(rows[peer, 4 + back])
            kind = left >> 4
            a, b = left & 3, (left >> 2) & 3
            check(right == (kind << 4 | a << 2 | b), "Observers disagree on their contact")
            depth = int(depths[home, slot])
            check(depth == depths[peer, back] and (kind == 3) == (depth == 0),
                  "Inconsistent enrollment or order")
            if depth:
                services.append((depth, home, peer, a, b, kind))

    loads = rows[:, 0].copy()
    # The control exchanges two whole one-load stocks at every quiet 1,1 contact.
    # Initial stocks and newly formed halves are uniquely tagged for auditing only.
    tags = list(range(n))
    formations = []
    later_reads = Counter()
    later_values = Counter()
    born_at = {}
    last_depth = {}
    for depth, home, peer, a, b, kind in sorted(services):
        check(last_depth.get(home, 0) < depth and last_depth.get(peer, 0) < depth,
              "Tied services at one observed endpoint")
        last_depth[home] = last_depth[peer] = depth
        check((loads[home], loads[peer]) == (a, b), "Replayed readings differ from observers")
        for owner, value in ((home, a), (peer, b)):
            if owner in born_at:
                later_reads[owner] += 1
                later_values[value] += 1
        if {a, b} == {0, 2}:
            check(kind == 1 and home not in born_at and peer not in born_at, "Unexpected formation")
            born_at[home] = born_at[peer] = depth
            formations.append((home, peer))
            loads[home] = loads[peer] = 1
            tags[home], tags[peer] = n + home, n + peer
        else:
            check(kind == 0, "Wrong quiet decision")
            if a == b == 1:
                tags[home], tags[peer] = tags[peer], tags[home]
    check(np.array_equal(loads, rows[:, 1]), "Final occupancy disagrees with primary cut")
    positions = {tag: owner for owner, tag in enumerate(tags)}
    paired_followups = []
    separated = 0
    displaced = 0
    first_separation = None
    histogram = Counter()
    for home, peer in formations:
        left, right = later_reads[home], later_reads[peer]
        histogram[str(left + right)] += 1
        ends = positions[n + home], positions[n + peer]
        local = set(ends) == {home, peer}
        adjacent = ends[1] in graph[ends[0]]
        displaced += int(not local)
        separated += int(not adjacent)
        if left and right:
            paired_followups.append((home, peer, adjacent))
            if not adjacent and first_separation is None:
                first_separation = {"forming_endpoints": [home, peer], "later_contacts": [left, right],
                                    "control_final_locations": list(ends)}
    return {
        "level": level, "seed": seed, "owners": n, "enrolled_primary_contacts": len(services),
        "native_formations": len(formations), "formations_with_later_reads_at_both_ends": len(paired_followups),
        "direct_later_unit_reads_on_formed_ends": later_values[1],
        "direct_later_other_load_reads_on_formed_ends": later_values[0] + later_values[2],
        "maximum_later_contacts_at_one_forming_endpoint": max(later_reads.values(), default=0),
        "formations_by_total_later_endpoint_reads": dict(sorted(histogram.items())),
        "control_displaced_from_original_pair_of_sites": displaced,
        "control_separated_at_primary_close": separated,
        "control_separated_with_both_endpoints_reread": sum(int(not adjacent) for _,_,adjacent in paired_followups),
        "first_control_separation_with_both_ends_reread": first_separation,
        "primary_rows_sha256": run["primary_rows_sha256"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-dir", type=Path, default=RUNS,
                        help="Directory containing the original or primary-only L1–4 NPZ archives")
    parser.add_argument("--manifest", type=Path, help="Registered L1–4 input manifest")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    manifest = json.loads((args.manifest or args.runs_dir / "manifest.json").read_text())
    receipt = {"law": manifest["release"],
               "comparisons": [scan(run, args.runs_dir) for run in manifest["runs"]]}
    if args.verify:
        check(receipt == json.loads((HERE / "results.json").read_text()), "Registered receipt differs")
    else:
        print(json.dumps(receipt, indent=2))
